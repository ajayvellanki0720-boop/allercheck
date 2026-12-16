"""Step 2 tests: the 80-mer identity screen and the exact k-mer screen.

All synthetic, no network, no downloaded database. The point is to pin the
arithmetic of the regulatory rule, not to assert anything biological.
"""
from __future__ import annotations

import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from allercheck import config, screen                        # noqa: E402
from allercheck.data.models import AllergenRecord            # noqa: E402
from allercheck.matchers import epitope, window              # noqa: E402
from allercheck.matchers.index import build_index, encode    # noqa: E402

RNG = random.Random(1234)


def rand_seq(n: int, rng: random.Random | None = None) -> str:
    rng = rng or RNG
    return "".join(rng.choice(config.STANDARD_AA) for _ in range(n))


def make_db(*sequences: str) -> list[AllergenRecord]:
    return [
        AllergenRecord(
            accession=f"TEST{i:03d}",
            entry_name=f"TEST{i:03d}_SYN",
            protein_name=f"Synthetic entry {i}",
            allergen_name=f"Syn t {i}",
            organism="Syntheticus testus",
            sequence=seq,
            source="synthetic",
        )
        for i, seq in enumerate(sequences)
    ]


def idx(*sequences: str):
    return build_index(make_db(*sequences))


# --------------------------------------------------------------- encoding
def test_encoding_separates_unknown_from_real():
    codes = encode("MAXK")
    assert codes[2] == 0, "X must encode to the unknown code"
    assert codes[0] != 0 and codes[3] != 0


def test_index_positions_round_trip():
    index = idx("AAAA", "CCCC")
    rid, off = index.local_position(int(index.offsets[1]) + 2)
    assert (rid, off) == (1, 2)


# ------------------------------------------------------- 80-mer identity
def test_identical_sequence_is_100_percent():
    seq = rand_seq(120)
    hits = window.scan_windows(seq, index=idx(seq))
    assert hits, "an identical sequence must produce a hit"
    assert hits[0].identity == 1.0
    assert hits[0].query_segment == hits[0].subject_segment
    assert set(hits[0].alignment_markup) == {"|"}


def test_threshold_is_strictly_greater_than_35_percent():
    """A window with exactly 28/80 (35.0%) must fail; 29/80 must pass."""
    base = rand_seq(80, random.Random(7))
    # Build a subject that matches the query in exactly `m` of 80 positions.
    def subject_with(m: int) -> str:
        chars = []
        for i, aa in enumerate(base):
            if i < m:
                chars.append(aa)
            else:
                other = next(c for c in config.STANDARD_AA if c != aa)
                chars.append(other)
        return "".join(chars)

    assert not window.scan_windows(base, index=idx(subject_with(28))), "35.0% must not pass"
    hits = window.scan_windows(base, index=idx(subject_with(29)))
    assert hits and hits[0].identity_pct == 36.3


def test_sequence_shorter_than_window_yields_nothing():
    assert window.scan_windows(rand_seq(79), index=idx(rand_seq(200))) == []


def test_unknown_residues_never_count_as_identity():
    seq = rand_seq(100, random.Random(3))
    masked = "X" * 100
    assert window.scan_windows(masked, index=idx(seq)) == []
    assert window.scan_windows(seq, index=idx(masked)) == []


def test_reported_coordinates_point_at_the_real_region():
    motif = rand_seq(80, random.Random(11))
    query = rand_seq(40, random.Random(12)) + motif + rand_seq(30, random.Random(13))
    subject = rand_seq(55, random.Random(14)) + motif + rand_seq(25, random.Random(15))
    hits = window.scan_windows(query, index=idx(subject))
    assert hits[0].identity == 1.0
    assert hits[0].query_start == 40
    assert hits[0].subject_start == 55
    assert query[hits[0].query_start : hits[0].query_end] == motif


def test_window_never_straddles_two_database_entries():
    """A 'match' assembled from the tails of two adjacent entries must not count."""
    seq = rand_seq(80, random.Random(21))
    first, second = seq[:40], seq[40:]
    hits = window.scan_windows(seq, index=idx(first + rand_seq(5), rand_seq(5) + second))
    assert all(h.identity < 1.0 for h in hits), "no hit may span an entry boundary"


def test_best_hit_per_allergen_only():
    motif = rand_seq(80, random.Random(31))
    subject = motif + rand_seq(20, random.Random(32)) + motif
    hits = window.scan_windows(motif, index=idx(subject))
    assert len(hits) == 1, "one allergen must contribute at most one window hit"


def test_chunking_matches_unchunked(monkeypatch):
    """The chunked scan must give the same answer as a single-chunk scan."""
    motif = rand_seq(80, random.Random(41))
    db = [rand_seq(300, random.Random(50 + i)) for i in range(6)]
    db[3] = db[3][:100] + motif + db[3][180:]
    index = idx(*db)
    full = window.scan_windows(motif, index=index)
    monkeypatch.setattr(window, "_CHUNK_RESIDUES", 137)
    chunked = window.scan_windows(motif, index=index)
    assert [(h.allergen.accession, h.identity, h.query_start, h.subject_start) for h in full] == \
           [(h.allergen.accession, h.identity, h.query_start, h.subject_start) for h in chunked]
    assert any(h.identity == 1.0 for h in full)


# ------------------------------------------------------------- epitopes
def test_exact_8mer_is_found_with_correct_positions():
    motif = "WYWYMKQH"
    query = rand_seq(30, random.Random(61)) + motif + rand_seq(30, random.Random(62))
    subject = rand_seq(12, random.Random(63)) + motif + rand_seq(12, random.Random(64))
    hits = epitope.find_epitope_matches(query, index=idx(subject), k=8)
    assert len(hits) == 1
    assert hits[0].kmer == motif
    assert hits[0].query_start == 30
    assert hits[0].subject_start == 12
    assert query[hits[0].query_start : hits[0].query_start + 8] == motif


def test_epitope_ignores_unknown_residues():
    assert epitope.find_epitope_matches("XXXXXXXX", index=idx("XXXXXXXXXXXX"), k=8) == []


def test_six_mer_screen_is_looser_than_eight_mer():
    motif = "MKQHWY"
    query = rand_seq(20, random.Random(71)) + motif + rand_seq(20, random.Random(72))
    index = idx(rand_seq(20, random.Random(73)) + motif + rand_seq(20, random.Random(74)))
    assert epitope.find_epitope_matches(query, index=index, k=6)
    assert epitope.find_epitope_matches(query, index=index, k=8) == []


def test_chance_expectation_scales_with_k():
    index = idx(rand_seq(5000, random.Random(81)))
    assert epitope.chance_expectation(index, 6, 300) > epitope.chance_expectation(index, 8, 300)
    # It must scale with query length too, not just with k.
    assert epitope.chance_expectation(index, 6, 600) > epitope.chance_expectation(index, 6, 100)
    assert epitope.chance_expectation(index, 8, 4) == 0


# --------------------------------------------------------------- screen
def test_screen_sequence_collects_both_signals():
    seq = rand_seq(150, random.Random(91))
    result = screen.screen_sequence(seq, index=idx(seq), name="self", score=False)
    assert result.query.name == "self"
    assert result.window_hits and result.window_hits[0].identity == 1.0
    assert any(h.k == 8 for h in result.epitope_hits)
    assert result.score is None, "score=False must leave scoring to the caller"


def test_screen_notes_short_sequence():
    result = screen.screen_sequence(rand_seq(40), index=idx(rand_seq(200)))
    assert any("shorter than" in n for n in result.notes)


def test_unrelated_random_sequences_do_not_trip_the_rule():
    """A control: random sequences must not clear 35% identity over 80 aa."""
    query = rand_seq(250, random.Random(101))
    db = [rand_seq(400, random.Random(200 + i)) for i in range(20)]
    hits = window.scan_windows(query, index=idx(*db))
    assert hits == [], f"false positive on random sequence: {hits[:1]}"


# ------------------------------------------------------- epitope collapse
def test_collapse_runs_merges_one_shared_region_into_one_hit():
    """A 20-aa shared stretch is one finding, not thirteen overlapping 8-mers."""
    shared = rand_seq(20, random.Random(111))
    query = rand_seq(15, random.Random(112)) + shared + rand_seq(15, random.Random(113))
    subject = rand_seq(7, random.Random(114)) + shared + rand_seq(7, random.Random(115))
    index = idx(subject)
    raw = epitope.find_epitope_matches(query, index=index, k=8)
    assert len(raw) == 13, "sanity: the raw screen does report every overlapping 8-mer"
    merged = epitope.collapse_runs(raw)
    assert len(merged) == 1
    assert merged[0].kmer == shared
    assert merged[0].k == 20
    assert merged[0].query_start == 15
    assert merged[0].subject_start == 7


def test_collapse_runs_keeps_separate_regions_apart():
    a = rand_seq(10, random.Random(121))
    b = rand_seq(10, random.Random(122))
    query = a + rand_seq(30, random.Random(123)) + b
    subject = a + rand_seq(30, random.Random(124)) + b
    merged = epitope.collapse_runs(epitope.find_epitope_matches(query, index=idx(subject), k=8))
    assert len(merged) == 2
    assert {h.kmer for h in merged} == {a, b}


def test_collapse_runs_on_empty_input():
    assert epitope.collapse_runs([]) == []
