"""Central paths and tunable constants for AllerCheck."""
from __future__ import annotations

import os
from pathlib import Path

# ---------------------------------------------------------------- paths
PKG_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = PKG_ROOT.parent

DATA_DIR = Path(os.environ.get("ALLERCHECK_DATA", PROJECT_ROOT / "data"))
RAW_DIR = DATA_DIR / "raw"
CACHE_DIR = DATA_DIR / "cache"

ALLERGEN_TSV = RAW_DIR / "uniprot_allergens.tsv"
ALLERGEN_PARQUET = DATA_DIR / "allergens.parquet"
ALLERGEN_FASTA = DATA_DIR / "allergens.fasta"
DB_META_JSON = DATA_DIR / "db_meta.json"

for _d in (DATA_DIR, RAW_DIR, CACHE_DIR):
    _d.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- biology
# The 20 standard amino acids. Everything else (X, B, Z, U, O, *) is
# treated as "unknown" and never counts as an identity match.
STANDARD_AA = "ACDEFGHIKLMNPQRSTVWY"

# Minimum length we accept into the reference database. Short fragments
# make the 80-mer rule meaningless and inflate false positives.
MIN_DB_SEQ_LEN = 30

# ---------------------------------------------------------------- rules
# Codex Alimentarius / EFSA bioinformatics screen: a window of 80 amino
# acids with >35% identity to a known allergen flags possible
# cross-reactivity.
WINDOW_SIZE = 80
IDENTITY_THRESHOLD = 0.35

# Exact contiguous match lengths used as a proxy for shared linear IgE
# epitopes. 8-mer is the commonly cited screen; 6-mer is the older,
# far noisier Codex criterion and is reported but down-weighted.
EPITOPE_K_STRICT = 8
EPITOPE_K_LOOSE = 6

# ---------------------------------------------------------------- scoring
BAND_LOW_MAX = 33.0
BAND_MEDIUM_MAX = 66.0
