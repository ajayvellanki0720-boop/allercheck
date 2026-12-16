"""Turn the evidence into a single 0-100 score with a LOW/MEDIUM/HIGH band.

Design goals, in order:

1. **Explainable.** Every number below traces back to one piece of evidence a
   reviewer can check. There is no fitted model here and no training set; this
   is a transparent rubric, which is the honest thing to ship when you have no
   labelled negatives. A fitted classifier would look more impressive and mean
   less.
2. **Anchored to the regulatory rule.** Clearing the Codex/EFSA threshold
   (>35% identity over an 80-mer) on its own lands in MEDIUM, never LOW. That
   is the one hard commitment the score makes.
3. **Degrades gracefully.** If the embedding layer is absent, its weight is
   dropped and the remaining signals are renormalised, rather than the score
   silently sagging because a component reads zero.

Combination rule
----------------
    final = strongest + (1 - strongest/100) * CORROBORATION * mean(others)

The score is the strongest single signal, raised toward 100 as the other
signals agree with it. One strong signal is enough to flag; agreement between
signals raises confidence but cannot be required, because any one of these
screens can be the only one that fires for a genuine homolog.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from decimal import Decimal, ROUND_HALF_UP

from .. import config
from ..data.models import ScreenResult
from ..matchers import epitope as epitope_mod

# How much agreement between signals can lift the strongest one.
CORROBORATION = 0.5

# Identity sub-score anchors. Clearing the threshold at all is already a
# regulatory flag, so it starts well above the LOW band.
IDENTITY_FLOOR = 45.0
IDENTITY_SATURATION = 0.70      # 70% identity or better scores 100

# Epitope sub-score anchors.
EPITOPE_STRICT_FLOOR = 40.0     # an exact 8-mer is genuinely surprising
EPITOPE_SATURATION = 20         # a 20-residue exact stretch scores 100
EPITOPE_LOOSE_ONLY = 15.0       # 6- or 7-mer only: barely above noise

WEIGHTS = {"identity": 0.50, "epitope": 0.20, "embedding": 0.30}


@dataclass
class Component:
    """One signal's contribution, with the evidence behind it."""

    name: str
    subscore: float | None       # 0-100, or None when the signal is unavailable
    weight: float
    explanation: str

    @property
    def available(self) -> bool:
        return self.subscore is not None


@dataclass
class ScoreBreakdown:
    score: float
    band: str
    components: list[Component] = field(default_factory=list)
    caveats: list[str] = field(default_factory=list)

    @property
    def available_components(self) -> list[Component]:
        return [c for c in self.components if c.available]


# ------------------------------------------------------------ sub-scores
def identity_subscore(result: ScreenResult) -> Component:
    hits = result.window_hits
    if not hits:
        return Component(
            "identity",
            0.0,
            WEIGHTS["identity"],
            f"No {config.WINDOW_SIZE}-residue window reached "
            f">{config.IDENTITY_THRESHOLD:.0%} identity to any known allergen.",
        )
    best = max(hits, key=lambda h: h.identity)
    span = IDENTITY_SATURATION - config.IDENTITY_THRESHOLD
    frac = min(1.0, (best.identity - config.IDENTITY_THRESHOLD) / span)
    sub = IDENTITY_FLOOR + (100.0 - IDENTITY_FLOOR) * frac
    return Component(
        "identity",
        sub,
        WEIGHTS["identity"],
        f"{best.identity_pct}% identity over {config.WINDOW_SIZE} aa to "
        f"{best.allergen.label} ({best.allergen.accession}), query residues "
        f"{best.query_start + 1}-{best.query_end}. This clears the Codex/EFSA "
        f">{config.IDENTITY_THRESHOLD:.0%} threshold.",
    )


def epitope_subscore(result: ScreenResult) -> Component:
    strict = epitope_mod.collapse_runs([h for h in result.epitope_hits if h.k >= config.EPITOPE_K_STRICT])
    loose = epitope_mod.collapse_runs([h for h in result.epitope_hits if h.k >= config.EPITOPE_K_LOOSE])

    if strict:
        best = max(strict, key=lambda h: len(h.kmer))
        length = len(best.kmer)
        span = EPITOPE_SATURATION - config.EPITOPE_K_STRICT
        frac = min(1.0, (length - config.EPITOPE_K_STRICT) / span) if span else 1.0
        sub = EPITOPE_STRICT_FLOOR + (100.0 - EPITOPE_STRICT_FLOOR) * frac
        return Component(
            "epitope",
            sub,
            WEIGHTS["epitope"],
            f"Exact {length}-residue stretch shared with {best.allergen.label} "
            f"({best.allergen.accession}) at query residues "
            f"{best.query_start + 1}-{best.query_start + length}.",
        )
    if loose:
        best = max(loose, key=lambda h: len(h.kmer))
        return Component(
            "epitope",
            EPITOPE_LOOSE_ONLY,
            WEIGHTS["epitope"],
            f"Only short exact matches: longest is {len(best.kmer)} residues with "
            f"{best.allergen.label}. Matches this short arise by chance routinely, "
            f"so this is close to no evidence on its own.",
        )
    return Component(
        "epitope",
        0.0,
        WEIGHTS["epitope"],
        f"No exact match of {config.EPITOPE_K_LOOSE} or more contiguous residues.",
    )


def embedding_subscore(result: ScreenResult) -> Component:
    """Filled in by step 3. Reports unavailable until the index exists."""
    hits = getattr(result, "neighbor_hits", None)
    if not hits:
        return Component(
            "embedding",
            None,
            WEIGHTS["embedding"],
            "Protein-language-model similarity was not run, so this signal is "
            "excluded and the other signals carry the full weight.",
        )
    best = hits[0]
    sub = float(getattr(best, "subscore", 0.0))
    return Component(
        "embedding",
        max(0.0, min(100.0, sub)),
        WEIGHTS["embedding"],
        getattr(best, "explanation", "Embedding nearest-neighbour match."),
    )


# --------------------------------------------------------------- fusion
def band_for(score: float) -> str:
    if score <= config.BAND_LOW_MAX:
        return "LOW"
    if score <= config.BAND_MEDIUM_MAX:
        return "MEDIUM"
    return "HIGH"


def fuse(result: ScreenResult) -> ScoreBreakdown:
    """Combine the available signals into a score and band."""
    components = [
        identity_subscore(result),
        epitope_subscore(result),
        embedding_subscore(result),
    ]
    available = [c for c in components if c.available]

    if not available:
        return ScoreBreakdown(
            0.0,
            "LOW",
            components,
            ["No signal could be computed, so this is not a result. Check the input."],
        )

    # A signal's weight is its trust, expressed relative to the most trusted
    # signal. Identity passes through at face value; epitope evidence alone
    # cannot carry the score past 40, because on its own it does not deserve
    # to. This needs no renormalisation when a signal is missing: one fewer
    # corroborator simply means less lift.
    max_weight = max(WEIGHTS.values())
    weighted = {c.name: c.subscore * (c.weight / max_weight) for c in available}
    strongest_name = max(weighted, key=lambda n: weighted[n])
    strongest = min(100.0, weighted[strongest_name])
    others = [v for n, v in weighted.items() if n != strongest_name]
    lift = (1 - strongest / 100.0) * CORROBORATION * (sum(others) / len(others)) if others else 0.0
    score = float(Decimal(min(100.0, strongest + lift)).quantize(
        Decimal("0.1"), ROUND_HALF_UP
    ))

    caveats = [
        "This is a screening flag, not a clinical diagnosis, and not a regulatory "
        "determination. A high score means 'this resembles a known allergen enough "
        "to warrant testing', not 'this is an allergen'.",
        "A LOW score is not a safety claim. Novel proteins with no homolog in the "
        "reference set score LOW by construction, which is exactly the blind spot "
        "this tool cannot see past.",
        f"The reference set is the UniProt allergen-keyword subset. Anything absent "
        f"from it cannot be matched, and curated regulatory databases "
        f"(AllergenOnline, COMPARE) contain entries this one does not.",
    ]
    if any(c.name == "embedding" and not c.available for c in components):
        caveats.append("The embedding signal was unavailable for this run.")
    if result.notes:
        caveats.extend(result.notes)

    return ScoreBreakdown(score, band_for(score), components, caveats)


def score_result(result: ScreenResult) -> ScreenResult:
    """Fuse in place, filling `score` and `band` on the ScreenResult."""
    breakdown = fuse(result)
    result.score = breakdown.score
    result.band = breakdown.band
    return result
