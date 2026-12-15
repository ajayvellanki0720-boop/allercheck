"""Exact contiguous k-mer matching, as a proxy for shared linear IgE epitopes.

The Codex Alimentarius decision tree also asks for an exact match of 6 or more
contiguous amino acids. That criterion is known to be very noisy: with ~10^6
residues in the reference set, short exact matches arise by chance constantly,
which is why a 6-mer hit on its own means close to nothing and why most modern
practice uses 8-mers or drops the criterion entirely.

AllerCheck reports both lengths, labels how surprising each is, and the
scoring layer weights the 8-mer evidence far more heavily than the 6-mer.
"""
from __future__ import annotations

from collections import defaultdict

from .. import config
from ..data.models import EpitopeHit
from .index import AllergenIndex, get_index

def build_kmer_table(index: AllergenIndex, k: int) -> dict[str, list[tuple[int, int]]]:
    """Index every k-mer in the database. Built once per (database, k).

    Cached on the index instance, keyed by k. The value maps a k-mer to the
    list of (record index, offset within that record) where it occurs.
    """
    key = f"kmers:{k}"
    cached = index.derived.get(key)
    if cached is not None:
        return cached

    table: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for rid, rec in enumerate(index.records):
        seq = rec.sequence
        for pos in range(len(seq) - k + 1):
            kmer = seq[pos : pos + k]
            if "X" in kmer:                     # unknown residues are not evidence
                continue
            table[kmer].append((rid, pos))
    table = dict(table)
    index.derived[key] = table
    return table


def chance_expectation(index: AllergenIndex, k: int, query_length: int) -> float:
    """Rough expected number of chance hits, as a sanity note.

    Every one of the query's (query_length - k + 1) k-mers gets its shot at
    every one of the database's positions, so the expectation scales with both.
    Assumes residues are independent and uniform over 20 amino acids, which
    understates chance hits in low-complexity or compositionally biased
    regions, so treat it as an order of magnitude and not as a p-value.
    """
    n_query_kmers = max(0, query_length - k + 1)
    return n_query_kmers * index.n_residues / (20.0**k)


def find_epitope_matches(
    query_sequence: str,
    index: AllergenIndex | None = None,
    k: int = config.EPITOPE_K_STRICT,
    max_hits: int = 200,
) -> list[EpitopeHit]:
    """Every exact k-mer shared between the query and the reference set."""
    index = index if index is not None else get_index()
    if len(query_sequence) < k:
        return []
    table = build_kmer_table(index, k)

    hits: list[EpitopeHit] = []
    for pos in range(len(query_sequence) - k + 1):
        kmer = query_sequence[pos : pos + k]
        if "X" in kmer:
            continue
        for rid, spos in table.get(kmer, ()):
            hits.append(
                EpitopeHit(
                    allergen=index.records[rid],
                    kmer=kmer,
                    k=k,
                    query_start=pos,
                    subject_start=spos,
                )
            )
            if len(hits) >= max_hits:
                return hits
    return hits


def find_all_epitope_matches(
    query_sequence: str,
    index: AllergenIndex | None = None,
) -> dict[int, list[EpitopeHit]]:
    """Both the strict (8-mer) and loose (6-mer) screens, keyed by k."""
    index = index if index is not None else get_index()
    return {
        config.EPITOPE_K_STRICT: find_epitope_matches(
            query_sequence, index, k=config.EPITOPE_K_STRICT
        ),
        config.EPITOPE_K_LOOSE: find_epitope_matches(
            query_sequence, index, k=config.EPITOPE_K_LOOSE
        ),
    }


def collapse_runs(hits: list[EpitopeHit]) -> list[EpitopeHit]:
    """Merge overlapping k-mer hits into maximal shared stretches.

    A 20-residue region shared with one allergen produces 13 overlapping
    8-mer hits, which is one piece of evidence reported thirteen times. This
    collapses each consecutive run (same allergen, same diagonal, positions
    advancing in step) into a single hit whose `kmer` is the whole stretch.
    """
    if not hits:
        return []
    ordered = sorted(
        hits, key=lambda h: (h.allergen.accession, h.subject_start - h.query_start, h.query_start)
    )
    merged: list[EpitopeHit] = []
    current = ordered[0]
    run_end = current.query_start + current.k          # exclusive, in query coords
    for h in ordered[1:]:
        same_diagonal = (
            h.allergen.accession == current.allergen.accession
            and (h.subject_start - h.query_start) == (current.subject_start - current.query_start)
        )
        if same_diagonal and h.query_start <= run_end:
            run_end = max(run_end, h.query_start + h.k)
            continue
        merged.append(_finish(current, run_end))
        current, run_end = h, h.query_start + h.k
    merged.append(_finish(current, run_end))
    merged.sort(key=lambda h: (-h.k, h.allergen.accession, h.query_start))
    return merged


def _finish(start_hit: EpitopeHit, run_end: int) -> EpitopeHit:
    length = run_end - start_hit.query_start
    if length == start_hit.k:
        return start_hit
    seq = start_hit.allergen.sequence
    stretch = seq[start_hit.subject_start : start_hit.subject_start + length]
    return EpitopeHit(
        allergen=start_hit.allergen,
        kmer=stretch,
        k=length,
        query_start=start_hit.query_start,
        subject_start=start_hit.subject_start,
    )
