"""ESM-2 embeddings + nearest-neighbour search against the allergen database.

Why this layer exists
---------------------
The 80-mer identity rule only sees homology that survives as literal residue
matches. Proteins can share a fold, a surface, and cross-reactive epitopes at
identity levels the rule ignores. A protein language model embeds sequences
into a space where remote relatives sit close together, so nearest-neighbour
search can surface resemblances the rule misses.

Why `esm2_t12_35M_UR50D`
------------------------
It is the smallest ESM-2 checkpoint whose embeddings still separate protein
families usefully: 12 layers, 480-dimensional, ~35M parameters, ~150 MB. It
runs on a laptop CPU in well under a second per sequence. The larger
checkpoints are better and are not worth a 2.5 GB download and a 20x slowdown
for a screening tool.

How the similarity is calibrated
--------------------------------
A raw cosine similarity is not interpretable: protein embeddings are not
uniformly spread, and amino-acid composition alone pushes similarity up. So
for every query we also embed N shuffled copies of that same query. Shuffling
destroys the sequence order while preserving composition exactly, which gives
a per-query null distribution of "how similar does something with exactly this
composition get to the allergen set by chance". The reported signal is how far
the real sequence sits above its own null, in standard deviations. That makes
the number comparable across queries, and it is why a composition-biased
sequence does not automatically look alarming.

No FAISS. The reference set is a few thousand vectors, so an exact
normalised matrix multiply is both faster than an approximate index and gives
exact answers. FAISS would be added only if the reference set grew past
~10^6 vectors.
"""
from __future__ import annotations

import hashlib
import json
import random
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .. import config
from ..data.models import AllergenRecord

MODEL_NAME = "facebook/esm2_t12_35M_UR50D"
EMBED_DIM = 480
MAX_TOKENS = 1022            # ESM-2 positional limit, minus BOS/EOS
N_SHUFFLES = 16              # null-distribution samples per query
BATCH_SIZE = 8

# Null z-score anchors for turning calibrated similarity into a 0-100 signal.
# Below Z_FLOOR the sequence is indistinguishable from its own shuffles. The
# floor is deliberately above the 2-sigma mark: the null is estimated from
# only N_SHUFFLES samples, so its standard deviation is itself noisy, and
# unrelated sequences land just past 2 sigma often enough to matter.
Z_FLOOR = 3.0
Z_SATURATION = 8.0


@dataclass
class NeighborHit:
    """One embedding-space neighbour, shaped for the scoring layer."""

    allergen: AllergenRecord
    cosine: float
    z_score: float
    subscore: float
    explanation: str


# ------------------------------------------------------------- the model
class EsmEmbedder:
    """Lazily-loaded ESM-2 encoder producing L2-normalised mean-pooled vectors."""

    def __init__(self, model_name: str = MODEL_NAME, device: str = "cpu"):
        self.model_name = model_name
        self.device = device
        self._model = None
        self._tokenizer = None

    def _load(self) -> None:
        if self._model is not None:
            return
        try:
            import torch
            from transformers import AutoModel, AutoTokenizer
        except ImportError as exc:  # pragma: no cover - environment dependent
            raise RuntimeError(
                "The embedding layer needs torch and transformers:\n"
                "  pip install torch --index-url https://download.pytorch.org/whl/cpu\n"
                "  pip install transformers\n"
                "AllerCheck runs without them; the rule-based screen is unaffected."
            ) from exc

        torch.set_num_threads(max(1, (torch.get_num_threads() or 4)))
        self._tokenizer = AutoTokenizer.from_pretrained(self.model_name)
        self._model = AutoModel.from_pretrained(self.model_name).to(self.device).eval()

    @property
    def available(self) -> bool:
        try:
            import torch                     # noqa: F401
            import transformers              # noqa: F401
        except ImportError:
            return False
        return True

    def embed(self, sequences: list[str], batch_size: int = BATCH_SIZE,
              progress: bool = False) -> np.ndarray:
        """Embed sequences -> (n, EMBED_DIM) float32, each row L2-normalised.

        Pooling is the mean over real residue positions only; the BOS/EOS and
        padding tokens are masked out, which matters because padding a short
        sequence in a batch would otherwise drag its vector around.
        """
        import torch

        self._load()
        out = np.zeros((len(sequences), EMBED_DIM), dtype=np.float32)
        for start in range(0, len(sequences), batch_size):
            batch = [s[:MAX_TOKENS] for s in sequences[start : start + batch_size]]
            enc = self._tokenizer(batch, return_tensors="pt", padding=True,
                                  truncation=True, max_length=MAX_TOKENS + 2)
            with torch.no_grad():
                hidden = self._model(**enc).last_hidden_state      # (b, t, d)

            mask = enc["attention_mask"].clone()
            mask[:, 0] = 0                                          # BOS
            lengths = enc["attention_mask"].sum(dim=1)
            for i, length in enumerate(lengths.tolist()):
                mask[i, length - 1] = 0                             # EOS
            m = mask.unsqueeze(-1).to(hidden.dtype)
            pooled = (hidden * m).sum(dim=1) / m.sum(dim=1).clamp(min=1)
            pooled = torch.nn.functional.normalize(pooled, dim=1)
            out[start : start + len(batch)] = pooled.cpu().numpy()
            if progress:
                done = min(start + len(batch), len(sequences))
                print(f"  embedded {done}/{len(sequences)}", end="\r", flush=True)
        if progress:
            print()
        return out


# --------------------------------------------------------- the DB index
def _db_fingerprint(records: list[AllergenRecord], model_name: str) -> str:
    h = hashlib.sha256(model_name.encode())
    for r in records:
        h.update(r.accession.encode())
        h.update(r.sequence.encode())
    return h.hexdigest()[:16]


class EmbeddingIndex:
    """Embedded allergen database with exact cosine nearest-neighbour search."""

    def __init__(self, records: list[AllergenRecord], vectors: np.ndarray,
                 model_name: str = MODEL_NAME):
        if len(records) != vectors.shape[0]:
            raise ValueError("records and vectors disagree in length")
        self.records = records
        self.vectors = vectors
        self.model_name = model_name

    # -- persistence ----------------------------------------------------
    @staticmethod
    def cache_paths(fingerprint: str) -> tuple[Path, Path]:
        return (
            config.CACHE_DIR / f"embeddings_{fingerprint}.npy",
            config.CACHE_DIR / f"embeddings_{fingerprint}.json",
        )

    @classmethod
    def build(
        cls,
        records: list[AllergenRecord],
        embedder: EsmEmbedder | None = None,
        force: bool = False,
        verbose: bool = True,
    ) -> "EmbeddingIndex":
        """Embed the database, reusing the on-disk cache when it matches."""
        embedder = embedder or EsmEmbedder()
        fp = _db_fingerprint(records, embedder.model_name)
        vec_path, meta_path = cls.cache_paths(fp)

        if vec_path.exists() and not force:
            if verbose:
                print(f"[cache] embeddings for {len(records):,} sequences ({vec_path.name})")
            return cls(records, np.load(vec_path), embedder.model_name)

        if verbose:
            print(f"Embedding {len(records):,} allergen sequences with "
                  f"{embedder.model_name} (one-time, cached afterwards)...")
        vectors = embedder.embed([r.sequence for r in records], progress=verbose)
        np.save(vec_path, vectors)
        meta_path.write_text(json.dumps({
            "model": embedder.model_name,
            "n_sequences": len(records),
            "dim": int(vectors.shape[1]),
            "fingerprint": fp,
        }, indent=2))
        return cls(records, vectors, embedder.model_name)

    # -- search ---------------------------------------------------------
    def similarities(self, query_vector: np.ndarray) -> np.ndarray:
        """Cosine similarity to every database entry (both sides normalised)."""
        return self.vectors @ query_vector.astype(np.float32)

    def nearest(self, query_vector: np.ndarray, k: int = 5) -> list[tuple[int, float]]:
        sims = self.similarities(query_vector)
        k = min(k, sims.size)
        top = np.argpartition(-sims, k - 1)[:k]
        top = top[np.argsort(-sims[top])]
        return [(int(i), float(sims[i])) for i in top]


# ------------------------------------------------------------ the query
def _shuffled(sequence: str, n: int, seed: int = 0) -> list[str]:
    rng = random.Random(seed)
    out = []
    chars = list(sequence)
    for _ in range(n):
        rng.shuffle(chars)
        out.append("".join(chars))
    return out


def z_to_subscore(z: float) -> float:
    """Map a null z-score onto the 0-100 scale the fusion layer expects."""
    if z <= Z_FLOOR:
        return 0.0
    frac = min(1.0, (z - Z_FLOOR) / (Z_SATURATION - Z_FLOOR))
    return round(100.0 * frac, 1)


def find_neighbors(
    query_sequence: str,
    index: EmbeddingIndex,
    embedder: EsmEmbedder | None = None,
    k: int = 5,
    n_shuffles: int = N_SHUFFLES,
) -> list[NeighborHit]:
    """Nearest allergens in embedding space, calibrated against shuffled nulls."""
    embedder = embedder or EsmEmbedder()
    if len(query_sequence) < 10:
        return []

    batch = [query_sequence] + _shuffled(query_sequence, n_shuffles)
    vectors = embedder.embed(batch)
    query_vec, null_vecs = vectors[0], vectors[1:]

    null_max = np.array([index.similarities(v).max() for v in null_vecs])
    null_mean, null_std = float(null_max.mean()), float(null_max.std())
    scale = null_std if null_std > 1e-6 else 1e-6

    hits: list[NeighborHit] = []
    for idx, cosine in index.nearest(query_vec, k=k):
        rec = index.records[idx]
        z = (cosine - null_mean) / scale
        sub = z_to_subscore(z)
        hits.append(
            NeighborHit(
                allergen=rec,
                cosine=round(cosine, 4),
                z_score=round(z, 2),
                subscore=sub,
                explanation=(
                    f"Embedding-space nearest neighbour is {rec.label} "
                    f"({rec.accession}) at cosine {cosine:.3f}, which is {z:.1f} standard "
                    f"deviations above what shuffled copies of this same sequence reach "
                    f"(null mean {null_mean:.3f}). "
                    + (
                        "That is a real resemblance in the model's representation space, "
                        "not a composition artefact."
                        if z > Z_FLOOR
                        else "That is within the range of its own shuffles, so the "
                        "resemblance is most likely just amino-acid composition."
                    )
                ),
            )
        )
    return hits
