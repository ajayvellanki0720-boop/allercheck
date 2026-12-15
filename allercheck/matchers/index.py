"""Numeric encoding of the allergen database, shared by both matchers.

The database is concatenated into one array so the sliding-window scan can be
done as a handful of vectorised numpy operations instead of a Python loop over
every (query, allergen) pair. Sequences are separated by a sentinel code that
can never match a real residue, and a per-position sequence id lets us reject
any window that would straddle two entries.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np

from .. import config
from ..data.models import AllergenRecord

# code 0  -> unknown residue (X); never counts as an identity match
# codes 1..20 -> the standard amino acids
# code 255 -> sequence separator
UNKNOWN_CODE = 0
SEPARATOR_CODE = 255
_AA_TO_CODE = {aa: i + 1 for i, aa in enumerate(config.STANDARD_AA)}

_LOOKUP = np.full(256, UNKNOWN_CODE, dtype=np.uint8)
for _aa, _code in _AA_TO_CODE.items():
    _LOOKUP[ord(_aa)] = _code


def encode(sequence: str) -> np.ndarray:
    """Amino-acid string -> uint8 codes. Anything non-standard becomes 0."""
    if not sequence:
        return np.empty(0, dtype=np.uint8)
    raw = np.frombuffer(sequence.encode("ascii", "replace"), dtype=np.uint8)
    return _LOOKUP[raw]


@dataclass
class AllergenIndex:
    """The encoded, concatenated reference database."""

    records: list[AllergenRecord]
    codes: np.ndarray        # uint8, length N, with separators
    seq_id: np.ndarray       # int32, length N; -1 at separator positions
    offsets: np.ndarray      # int64, start position of each record in `codes`

    # Derived structures the matchers build on demand. These live on the
    # instance rather than in a module-level dict keyed by id(), because
    # CPython reuses ids after an object is collected and a stale entry would
    # silently hand one database the precomputed arrays of another.
    derived: dict[str, Any] = field(default_factory=dict, repr=False, compare=False)

    @property
    def n_records(self) -> int:
        return len(self.records)

    @property
    def n_residues(self) -> int:
        return int((self.seq_id >= 0).sum())

    def local_position(self, global_pos: int) -> tuple[int, int]:
        """Map a position in `codes` to (record index, offset within record)."""
        rec = int(self.seq_id[global_pos])
        if rec < 0:
            raise ValueError("position falls on a separator")
        return rec, int(global_pos - self.offsets[rec])


def build_index(records: list[AllergenRecord]) -> AllergenIndex:
    """Concatenate and encode the database. Runs once, then is cached."""
    pieces: list[np.ndarray] = []
    ids: list[np.ndarray] = []
    offsets: list[int] = []
    cursor = 0
    sep = np.array([SEPARATOR_CODE], dtype=np.uint8)
    sep_id = np.array([-1], dtype=np.int32)

    for i, rec in enumerate(records):
        enc = encode(rec.sequence)
        offsets.append(cursor)
        pieces.append(enc)
        ids.append(np.full(enc.size, i, dtype=np.int32))
        cursor += enc.size
        if i != len(records) - 1:
            pieces.append(sep)
            ids.append(sep_id)
            cursor += 1

    codes = np.concatenate(pieces) if pieces else np.empty(0, dtype=np.uint8)
    seq_id = np.concatenate(ids) if ids else np.empty(0, dtype=np.int32)
    return AllergenIndex(
        records=records,
        codes=codes,
        seq_id=seq_id,
        offsets=np.asarray(offsets, dtype=np.int64),
    )


_INDEX: AllergenIndex | None = None


def get_index(records: list[AllergenRecord] | None = None, refresh: bool = False) -> AllergenIndex:
    """Process-wide cached index. Pass `records` to index a custom database."""
    global _INDEX
    if records is not None:
        idx = build_index(records)
        if refresh or _INDEX is None:
            _INDEX = idx
        return idx
    if _INDEX is None or refresh:
        from ..data.loader import load_allergen_db

        _INDEX = build_index(load_allergen_db())
    return _INDEX
