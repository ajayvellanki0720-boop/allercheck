"""The 80-mer sliding-window identity screen.

Regulatory background
---------------------
Codex Alimentarius (2003) and the EFSA GMO panel ask for a sliding window of
80 amino acids, scanned against known allergens; a window with more than 35%
identity is treated as a possible cross-reactivity risk.

What this implementation does, precisely
----------------------------------------
It performs an **ungapped** diagonal scan: every 80-residue window of the
query is compared against every 80-residue window of every database entry at
every alignment offset, with no insertions or deletions allowed. The official
screen uses a gapped local alignment (FASTA/BLAST). Ungapped scanning is
therefore *conservative*: it will find every ungapped match, but can
under-report homology that only lines up once a gap is opened. This is stated
in the README and surfaced in the UI; it is the main place AllerCheck departs
from the regulatory procedure.

Positions where either sequence has a non-standard residue never count as an
identity match, and no window is allowed to straddle two database entries.
"""
from __future__ import annotations

import numpy as np

from .. import config
from ..data.models import AllergenRecord, WindowHit
from .index import AllergenIndex, UNKNOWN_CODE, encode, get_index

# Chunk the database along its length so peak memory stays modest on a laptop.
_CHUNK_RESIDUES = 60_000


def _window_ok(index: AllergenIndex, window_size: int) -> np.ndarray:
    """Per-position flag: a window starting here stays inside one entry."""
    key = f"window_ok:{window_size}"
    cached = index.derived.get(key)
    if cached is not None:
        return cached
    N = index.codes.size
    ok = np.zeros(N, dtype=bool)
    if N >= window_size:
        head = index.seq_id[: N - window_size + 1]
        tail = index.seq_id[window_size - 1 :]
        ok[: N - window_size + 1] = (head >= 0) & (head == tail)
    index.derived[key] = ok
    return ok


def _alignment_markup(a: str, b: str) -> str:
    return "".join("|" if x == y and x in config.STANDARD_AA else " " for x, y in zip(a, b))


def scan_windows(
    query_sequence: str,
    index: AllergenIndex | None = None,
    window_size: int = config.WINDOW_SIZE,
    identity_threshold: float = config.IDENTITY_THRESHOLD,
    max_hits: int = 25,
) -> list[WindowHit]:
    """Return the best passing window per allergen, strongest first.

    A hit is reported when identity over the window is *strictly greater* than
    ``identity_threshold``, matching the ">35%" wording of the standard.
    """
    index = index if index is not None else get_index()
    q = encode(query_sequence)
    L, N = q.size, index.codes.size
    if L < window_size or N < window_size:
        return []

    n_windows = L - window_size + 1
    min_matches = int(np.floor(identity_threshold * window_size)) + 1   # >35% of 80 -> >=29

    # Best (match_count, query_start, subject_start) seen for each allergen.
    best_count = np.zeros(index.n_records, dtype=np.int16)
    best_qpos = np.full(index.n_records, -1, dtype=np.int32)
    best_spos = np.full(index.n_records, -1, dtype=np.int32)

    for start in range(0, N, _CHUNK_RESIDUES):
        # Overlap by L so no diagonal is cut short at a chunk edge.
        stop = min(N, start + _CHUNK_RESIDUES + L)
        chunk = index.codes[start:stop]
        M = chunk.size
        if M < window_size:
            continue

        # diag[i, d] is True when query residue i matches the database residue
        # lying on alignment diagonal d. Column d is one ungapped alignment.
        n_diag = M
        diag = np.zeros((L, n_diag), dtype=np.uint8)
        for i in range(L):
            code = q[i]
            if code == UNKNOWN_CODE:
                continue                       # X never counts as a match
            row = (chunk == code)
            if i:
                diag[i, : n_diag - i] = row[i:]
            else:
                diag[i] = row

        # Windowed match counts along each diagonal, via a cumulative sum.
        cs = np.cumsum(diag, axis=0, dtype=np.int16)
        counts = np.empty((n_windows, n_diag), dtype=np.int16)
        counts[0] = cs[window_size - 1]
        if n_windows > 1:
            counts[1:] = cs[window_size:] - cs[: n_windows - 1]

        # Reject any window that runs off the chunk or crosses an entry
        # boundary. `window_ok` is a 1-D flag per database position, so the
        # mask is applied one query window at a time with a cheap slice
        # instead of materialising a second full-size 2-D array.
        window_ok = _window_ok(index, window_size)
        passing = counts >= min_matches
        for w in range(n_windows):
            limit = M - window_size - w + 1          # columns fully inside the chunk
            if limit <= 0:
                passing[w] = False
                continue
            passing[w, limit:] = False
            lo = start + w
            passing[w, :limit] &= window_ok[lo : lo + limit]

        if not passing.any():
            continue

        qs, ds = np.nonzero(passing)
        cvals = counts[qs, ds]
        starts = ds + qs + start                                 # subject start
        rec_ids = index.seq_id[starts]

        # Keep the single strongest window per allergen in this chunk.
        order = np.argsort(-cvals, kind="stable")
        qs, ds, cvals, starts, rec_ids = (
            qs[order], ds[order], cvals[order], starts[order], rec_ids[order]
        )
        _, first = np.unique(rec_ids, return_index=True)
        for j in first:
            rid = int(rec_ids[j])
            if cvals[j] > best_count[rid]:
                best_count[rid] = cvals[j]
                best_qpos[rid] = qs[j]
                best_spos[rid] = starts[j]

    hits: list[WindowHit] = []
    for rid in np.nonzero(best_count)[0]:
        rid = int(rid)
        rec: AllergenRecord = index.records[rid]
        qstart = int(best_qpos[rid])
        sstart_global = int(best_spos[rid])
        sstart = sstart_global - int(index.offsets[rid])
        q_seg = query_sequence[qstart : qstart + window_size]
        s_seg = rec.sequence[sstart : sstart + window_size]
        hits.append(
            WindowHit(
                allergen=rec,
                identity=int(best_count[rid]) / window_size,
                query_start=qstart,
                query_end=qstart + window_size,
                subject_start=sstart,
                subject_end=sstart + window_size,
                query_segment=q_seg,
                subject_segment=s_seg,
                alignment_markup=_alignment_markup(q_seg, s_seg),
            )
        )

    hits.sort(key=lambda h: (-h.identity, h.allergen.accession))
    return hits[:max_hits]
