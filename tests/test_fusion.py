"""Step 4 tests: the scoring rubric and its banding commitments."""
from __future__ import annotations

import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from allercheck import config, screen                        # noqa: E402
from allercheck.data.models import (                          # noqa: E402
    AllergenRecord, EpitopeHit, QuerySequence, ScreenResult, WindowHit,
)
from allercheck.scoring import fusion                         # noqa: E402

REC = AllergenRecord("Q6PSU2", "CONG7_ARAHY", "Conglutin-7", "Ara h 2",
                     "Arachis hypogaea", "M" * 200, "UniProt KW-0020 (reviewed)")


def make_result(identity: float | None = None, epitope_len: int | None = None) -> ScreenResult:
    r = ScreenResult(query=QuerySequence("q", "M" * 200))
    if identity is not None:
        seg = "A" * config.WINDOW_SIZE
        r.window_hits = [WindowHit(REC, identity, 0, config.WINDOW_SIZE, 0,
                                   config.WINDOW_SIZE, seg, seg, "|" * config.WINDOW_SIZE)]
    if epitope_len is not None:
        r.epitope_hits = [EpitopeHit(REC, "M" * epitope_len, epitope_len, 0, 0)]
    return r


# ------------------------------------------------------------- banding
def test_no_evidence_is_low_and_zero():
    b = fusion.fuse(make_result())
    assert b.score == 0.0
    assert b.band == "LOW"


def test_clearing_the_regulatory_threshold_is_never_low():
    """The one hard commitment: >35% over 80 aa must not be reported as LOW."""
    for identity in (0.3501, 0.40, 0.50, 0.99):
        b = fusion.fuse(make_result(identity=identity))
        assert b.band in ("MEDIUM", "HIGH"), f"{identity:.2%} was banded {b.band}"


def test_identical_to_a_known_allergen_is_high():
    b = fusion.fuse(make_result(identity=1.0, epitope_len=80))
    assert b.score >= 95
    assert b.band == "HIGH"


def test_score_is_monotone_in_identity():
    scores = [fusion.fuse(make_result(identity=i)).score
              for i in (0.36, 0.45, 0.55, 0.65, 0.80, 1.0)]
    assert scores == sorted(scores)


def test_score_is_monotone_in_epitope_length():
    scores = [fusion.fuse(make_result(epitope_len=k)).score for k in (6, 8, 12, 16, 20, 40)]
    assert scores == sorted(scores)


def test_epitope_evidence_alone_cannot_reach_high():
    """A shared exact stretch with no window homology is suggestive, not damning."""
    b = fusion.fuse(make_result(epitope_len=40))
    assert b.band != "HIGH", f"epitope-only evidence scored {b.score}"
    assert b.score > config.BAND_LOW_MAX


def test_short_exact_match_only_stays_low():
    b = fusion.fuse(make_result(epitope_len=6))
    assert b.band == "LOW"


def test_corroboration_raises_the_score():
    alone = fusion.fuse(make_result(identity=0.45)).score
    with_epitope = fusion.fuse(make_result(identity=0.45, epitope_len=16)).score
    assert with_epitope > alone


def test_score_never_leaves_the_0_100_range():
    for identity in (0.36, 0.5, 1.0):
        for k in (0, 8, 40, 200):
            b = fusion.fuse(make_result(identity=identity, epitope_len=k or None))
            assert 0.0 <= b.score <= 100.0


def test_band_boundaries():
    assert fusion.band_for(0) == "LOW"
    assert fusion.band_for(config.BAND_LOW_MAX) == "LOW"
    assert fusion.band_for(config.BAND_LOW_MAX + 0.1) == "MEDIUM"
    assert fusion.band_for(config.BAND_MEDIUM_MAX) == "MEDIUM"
    assert fusion.band_for(config.BAND_MEDIUM_MAX + 0.1) == "HIGH"
    assert fusion.band_for(100) == "HIGH"


# -------------------------------------------------------- graceful degradation
def test_missing_embedding_signal_is_excluded_not_counted_as_zero():
    b = fusion.fuse(make_result(identity=0.80))
    emb = next(c for c in b.components if c.name == "embedding")
    assert emb.subscore is None
    assert not emb.available
    assert "excluded" in emb.explanation
    # The identity signal must still be able to reach the top of the range.
    assert fusion.fuse(make_result(identity=1.0)).score == 100.0


def test_embedding_signal_is_used_when_present():
    class FakeNeighbor:
        subscore = 90.0
        explanation = "Nearest allergen neighbour at cosine 0.97."

    without = fusion.fuse(make_result(identity=0.40)).score
    r = make_result(identity=0.40)
    r.neighbor_hits = [FakeNeighbor()]
    b = fusion.fuse(r)
    assert b.score > without
    assert next(c for c in b.components if c.name == "embedding").available


# ----------------------------------------------------------------- evidence
def test_every_component_explains_itself():
    b = fusion.fuse(make_result(identity=0.62, epitope_len=11))
    for c in b.components:
        assert c.explanation and c.explanation.endswith((".", "!"))
    ident = next(c for c in b.components if c.name == "identity")
    assert "Ara h 2" in ident.explanation and "Q6PSU2" in ident.explanation
    assert "62.0%" in ident.explanation


def test_caveats_always_include_the_not_a_diagnosis_line():
    for r in (make_result(), make_result(identity=1.0)):
        b = fusion.fuse(r)
        joined = " ".join(b.caveats)
        assert "not a clinical diagnosis" in joined
        assert "LOW score is not a safety claim" in joined


def test_score_result_writes_back_onto_the_screen_result():
    r = make_result(identity=0.9)
    out = fusion.score_result(r)
    assert out is r
    assert r.score is not None and r.band == fusion.band_for(r.score)


# ----------------------------------------------------------- integration
def test_end_to_end_self_match_scores_high():
    rng = random.Random(9)
    seq = "".join(rng.choice(config.STANDARD_AA) for _ in range(200))
    from allercheck.matchers.index import build_index
    db = [AllergenRecord("T1", "T1_X", "p", "Syn t 1", "Org", seq, "synthetic")]
    result = fusion.score_result(screen.screen_sequence(seq, index=build_index(db)))
    assert result.band == "HIGH"


def test_end_to_end_unrelated_sequence_scores_low():
    from allercheck.matchers.index import build_index
    rng = random.Random(10)
    rs = lambda n: "".join(rng.choice(config.STANDARD_AA) for _ in range(n))  # noqa: E731
    db = [AllergenRecord(f"T{i}", f"T{i}_X", "p", "Syn t 1", "Org", rs(400), "synthetic")
          for i in range(20)]
    result = fusion.score_result(screen.screen_sequence(rs(250), index=build_index(db)))
    assert result.band == "LOW", f"false positive: scored {result.score}"
