"""Plain data containers shared across AllerCheck."""
from __future__ import annotations

from dataclasses import dataclass, field, asdict
from decimal import Decimal, ROUND_HALF_UP
from typing import Any


@dataclass(frozen=True)
class AllergenRecord:
    """One known-allergen entry in the reference database."""

    accession: str          # e.g. Q6PSU2
    entry_name: str         # e.g. CONG7_ARAHY
    protein_name: str       # UniProt recommended name
    allergen_name: str      # WHO/IUIS designation, e.g. "Ara h 2" ("" if none)
    organism: str           # e.g. "Arachis hypogaea"
    sequence: str
    source: str             # e.g. "UniProt KW-0020 (reviewed)"

    @property
    def label(self) -> str:
        """Short human label used in the UI."""
        if self.allergen_name:
            return f"{self.allergen_name} ({self.organism})"
        return f"{self.protein_name} ({self.organism})"

    @property
    def url(self) -> str:
        return f"https://www.uniprot.org/uniprotkb/{self.accession}"

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


@dataclass(frozen=True)
class QuerySequence:
    """A protein the user wants screened."""

    name: str
    sequence: str

    def __len__(self) -> int:  # pragma: no cover - trivial
        return len(self.sequence)


@dataclass
class WindowHit:
    """An 80-mer window that passed the identity threshold."""

    allergen: AllergenRecord
    identity: float          # 0-1, over the aligned window
    query_start: int         # 0-based, inclusive
    query_end: int           # exclusive
    subject_start: int
    subject_end: int
    query_segment: str
    subject_segment: str
    alignment_markup: str = ""   # '|' identical, ' ' otherwise

    @property
    def identity_pct(self) -> float:
        # Round half away from zero rather than Python's banker's rounding, so
        # this agrees with the browser engine on every displayed percentage.
        return float(Decimal(self.identity * 100).quantize(Decimal("0.1"), ROUND_HALF_UP))


@dataclass
class EpitopeHit:
    """An exact contiguous k-mer shared with a known allergen."""

    allergen: AllergenRecord
    kmer: str
    k: int
    query_start: int
    subject_start: int


@dataclass
class ScreenResult:
    """Everything AllerCheck knows about one query sequence."""

    query: QuerySequence
    window_hits: list[WindowHit] = field(default_factory=list)
    epitope_hits: list[EpitopeHit] = field(default_factory=list)
    neighbor_hits: list[Any] = field(default_factory=list)   # filled in step 3
    score: float | None = None                               # filled in step 4
    band: str | None = None
    notes: list[str] = field(default_factory=list)
