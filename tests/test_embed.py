"""Step 3 tests: nearest-neighbour search, null calibration, caching.

These run without torch and without the ESM-2 weights. A stub embedder stands
in for the model: it is order-sensitive (so shuffling a sequence genuinely
changes its vector, which is what the null calibration depends on) and
deterministic (so the tests do not flake). What is being tested here is
AllerCheck's logic around the model, not the model itself.
"""
from __future__ import annotations

import hashlib
import random
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from allercheck import config                                  # noqa: E402
from allercheck.data.models import AllergenRecord              # noqa: E402
from allercheck.embed import esm_index                         # noqa: E402

DIM = esm_index.EMBED_DIM


class StubEmbedder:
    """Deterministic, order-sensitive stand-in for ESM-2."""

    model_name = "stub-embedder"
    available = True

    def embed(self, sequences: list[str], batch_size: int = 8,
              progress: bool = False) -> np.ndarray:
        out = np.zeros((len(sequences), DIM), dtype=np.float32)
        for i, seq in enumerate(sequences):
            vec = np.zeros(DIM, dtype=np.float32)
            # Hash overlapping 3-mers so residue order matters.
            for p in range(max(0, len(seq) - 2)):
                h = int(hashlib.md5(seq[p : p + 3].encode()).hexdigest()[:8], 16)
                vec[h % DIM] += 1.0
            norm = np.linalg.norm(vec)
            out[i] = vec / norm if norm else vec
        return out


def rand_seq(n: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice(config.STANDARD_AA) for _ in range(n))


def make_records(seqs: list[str]) -> list[AllergenRecord]:
    return [
        AllergenRecord(f"A{i:03d}", f"A{i:03d}_X", f"Protein {i}", f"Syn t {i}",
                       "Syntheticus testus", s, "synthetic")
        for i, s in enumerate(seqs)
    ]


@pytest.fixture
def index(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "CACHE_DIR", tmp_path)
    seqs = [rand_seq(200, 100 + i) for i in range(12)]
    return esm_index.EmbeddingIndex.build(make_records(seqs), StubEmbedder(), verbose=False)


# ------------------------------------------------------------- the index
def test_vectors_are_normalised(index):
    norms = np.linalg.norm(index.vectors, axis=1)
    assert np.allclose(norms, 1.0, atol=1e-5)


def test_self_similarity_is_one(index):
    sims = index.similarities(index.vectors[3])
    assert sims[3] == pytest.approx(1.0, abs=1e-5)


def test_nearest_returns_sorted_descending(index):
    hits = index.nearest(index.vectors[5], k=4)
    assert hits[0][0] == 5, "a sequence must be its own nearest neighbour"
    assert [c for _, c in hits] == sorted([c for _, c in hits], reverse=True)


def test_nearest_k_larger_than_database_is_clamped(index):
    assert len(index.nearest(index.vectors[0], k=999)) == index.vectors.shape[0]


def test_records_and_vectors_must_agree():
    with pytest.raises(ValueError):
        esm_index.EmbeddingIndex(make_records([rand_seq(50, 1)]), np.zeros((3, DIM), np.float32))


# ------------------------------------------------------------- caching
def test_embeddings_are_cached_and_reused(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "CACHE_DIR", tmp_path)
    records = make_records([rand_seq(150, 200 + i) for i in range(5)])

    calls = {"n": 0}
    stub = StubEmbedder()
    inner = stub.embed

    def counting(seqs, **kw):
        calls["n"] += 1
        return inner(seqs, **kw)

    stub.embed = counting
    first = esm_index.EmbeddingIndex.build(records, stub, verbose=False)
    second = esm_index.EmbeddingIndex.build(records, stub, verbose=False)
    assert calls["n"] == 1, "the second build must come from cache"
    assert np.array_equal(first.vectors, second.vectors)


def test_cache_key_changes_when_the_database_changes(tmp_path, monkeypatch):
    monkeypatch.setattr(config, "CACHE_DIR", tmp_path)
    a = make_records([rand_seq(150, 1)])
    b = make_records([rand_seq(150, 2)])
    fp_a = esm_index._db_fingerprint(a, "stub-embedder")
    fp_b = esm_index._db_fingerprint(b, "stub-embedder")
    assert fp_a != fp_b, "a different reference set must not reuse stale vectors"


def test_cache_key_changes_with_the_model():
    recs = make_records([rand_seq(150, 1)])
    assert esm_index._db_fingerprint(recs, "model-a") != esm_index._db_fingerprint(recs, "model-b")


# --------------------------------------------------------- calibration
def test_shuffles_preserve_composition_but_change_order():
    seq = rand_seq(120, 7)
    shuffles = esm_index._shuffled(seq, 5, seed=1)
    assert len(shuffles) == 5
    for s in shuffles:
        assert sorted(s) == sorted(seq), "shuffling must preserve composition exactly"
    assert any(s != seq for s in shuffles)


def test_shuffles_are_deterministic():
    seq = rand_seq(100, 8)
    assert esm_index._shuffled(seq, 3, seed=42) == esm_index._shuffled(seq, 3, seed=42)


def test_z_to_subscore_anchors():
    assert esm_index.z_to_subscore(0) == 0.0
    assert esm_index.z_to_subscore(esm_index.Z_FLOOR) == 0.0
    assert esm_index.z_to_subscore(esm_index.Z_SATURATION) == 100.0
    assert esm_index.z_to_subscore(999) == 100.0
    mid = esm_index.z_to_subscore((esm_index.Z_FLOOR + esm_index.Z_SATURATION) / 2)
    assert 45 < mid < 55


def test_z_to_subscore_is_monotone():
    zs = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
    scores = [esm_index.z_to_subscore(z) for z in zs]
    assert scores == sorted(scores)


def test_near_identical_sequence_beats_its_null(index):
    """A sequence close to a database entry must score above its own shuffles."""
    target = index.records[4].sequence
    query = target[:150] + rand_seq(50, 999)          # 75% of a real entry
    hits = esm_index.find_neighbors(query, index, StubEmbedder(), k=3)
    assert hits
    assert hits[0].allergen.accession == "A004"
    assert hits[0].z_score > esm_index.Z_FLOOR, f"z was only {hits[0].z_score}"
    assert hits[0].subscore > 0
    assert "standard deviations above" in hits[0].explanation


def test_unrelated_sequence_does_not_beat_its_null(index):
    hits = esm_index.find_neighbors(rand_seq(200, 54321), index, StubEmbedder(), k=3)
    assert hits
    assert hits[0].subscore == 0.0, f"false positive: z={hits[0].z_score}"
    assert "composition" in hits[0].explanation


def test_very_short_query_is_refused(index):
    assert esm_index.find_neighbors("MAKL", index, StubEmbedder()) == []


def test_neighbor_hit_carries_what_the_scorer_needs(index):
    hit = esm_index.find_neighbors(index.records[2].sequence, index, StubEmbedder(), k=1)[0]
    assert hasattr(hit, "subscore") and hasattr(hit, "explanation")
    assert 0.0 <= hit.subscore <= 100.0
    assert -1.0 <= hit.cosine <= 1.0


# ------------------------------------------------- integration with fusion
def test_embedding_signal_feeds_the_fusion_layer(index):
    from allercheck.data.models import QuerySequence, ScreenResult
    from allercheck.scoring import fusion

    target = index.records[6].sequence
    result = ScreenResult(query=QuerySequence("q", target))
    result.neighbor_hits = esm_index.find_neighbors(target, index, StubEmbedder(), k=1)
    breakdown = fusion.fuse(result)
    emb = next(c for c in breakdown.components if c.name == "embedding")
    assert emb.available
    assert emb.subscore is not None and emb.subscore > 0
    assert breakdown.score > 0
