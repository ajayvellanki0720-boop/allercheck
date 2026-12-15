"""Top-level screening entry point. Steps 3 and 4 plug in here."""
from __future__ import annotations

import time

from . import config
from .data.loader import clean_sequence
from .data.models import QuerySequence, ScreenResult
from .matchers import epitope, window
from .matchers.index import AllergenIndex, get_index


def screen_sequence(
    sequence: str | QuerySequence,
    index: AllergenIndex | None = None,
    name: str = "query",
    embedding_index=None,
    embedder=None,
    score: bool = True,
) -> ScreenResult:
    """Run the screens over one sequence and return the evidence.

    The embedding layer is optional: pass `embedding_index` to include it.
    Without it the score is computed from the rule-based signals alone, with
    the embedding weight dropped rather than counted as zero.
    """
    if isinstance(sequence, QuerySequence):
        query = QuerySequence(sequence.name, clean_sequence(sequence.sequence))
    else:
        query = QuerySequence(name, clean_sequence(sequence))

    index = index if index is not None else get_index()
    result = ScreenResult(query=query)

    if len(query.sequence) < config.WINDOW_SIZE:
        result.notes.append(
            f"Sequence is {len(query.sequence)} aa, shorter than the {config.WINDOW_SIZE} aa "
            "regulatory window, so the identity screen was skipped. Epitope matching still ran."
        )

    t0 = time.perf_counter()
    result.window_hits = window.scan_windows(query.sequence, index=index)
    by_k = epitope.find_all_epitope_matches(query.sequence, index=index)
    result.epitope_hits = by_k[config.EPITOPE_K_STRICT] + by_k[config.EPITOPE_K_LOOSE]
    elapsed = time.perf_counter() - t0

    n6 = len(by_k[config.EPITOPE_K_LOOSE])
    if n6:
        expected = epitope.chance_expectation(
            index, config.EPITOPE_K_LOOSE, len(query.sequence)
        )
        result.notes.append(
            f"{n6} exact 6-mer match(es). Roughly {expected:.1f} would be expected by chance "
            "against a database this size, so 6-mer hits alone are weak evidence."
        )
    result.notes.append(f"Rule-based screen took {elapsed:.2f}s against "
                        f"{index.n_records:,} allergen sequences.")

    if embedding_index is not None:
        from .embed import esm_index as esm

        t1 = time.perf_counter()
        try:
            result.neighbor_hits = esm.find_neighbors(
                query.sequence, embedding_index, embedder
            )
            result.notes.append(
                f"Embedding search took {time.perf_counter() - t1:.2f}s "
                f"({esm.N_SHUFFLES} shuffled nulls embedded for calibration)."
            )
        except RuntimeError as exc:
            result.notes.append(f"Embedding layer unavailable: {exc}")

    if score:
        from .scoring.fusion import score_result

        score_result(result)
    return result


def screen_many(
    sequences: list[QuerySequence],
    index: AllergenIndex | None = None,
    embedding_index=None,
    embedder=None,
) -> list[ScreenResult]:
    index = index if index is not None else get_index()
    return [
        screen_sequence(s, index=index, embedding_index=embedding_index, embedder=embedder)
        for s in sequences
    ]
