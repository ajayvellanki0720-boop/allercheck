"""Parse the cached allergen download into AllergenRecord objects."""
from __future__ import annotations

import csv
import json
import re
from pathlib import Path
from typing import Iterable, Iterator

from .. import config
from .models import AllergenRecord, QuerySequence

# WHO/IUIS allergen nomenclature, e.g. "Ara h 2", "Bet v 1", "Gal d 1.0101".
# Three letters of genus + one of species + a number.
_IUIS = re.compile(r"\b([A-Z][a-z]{2})\s+([a-z]{1,2})\s+(\d+(?:\.\d+)?)\b")

_NON_AA = re.compile(f"[^{config.STANDARD_AA}]")


# ----------------------------------------------------------------- helpers
def clean_sequence(seq: str) -> str:
    """Uppercase, strip whitespace and any FASTA junk.

    Non-standard residues are kept as 'X' so positions stay faithful to the
    original numbering; they never count as an identity match.
    """
    seq = re.sub(r"\s+", "", seq).upper()
    return _NON_AA.sub("X", seq)


def extract_allergen_name(protein_name: str) -> str:
    """Pull the WHO/IUIS designation out of a UniProt protein name."""
    m = _IUIS.search(protein_name or "")
    if not m:
        return ""
    return f"{m.group(1)} {m.group(2)} {m.group(3)}"


# ----------------------------------------------------------------- parsing
def parse_uniprot_tsv(path: Path | None = None) -> list[AllergenRecord]:
    """Read the TSV written by download.fetch_uniprot_allergens."""
    path = Path(path or config.ALLERGEN_TSV)
    if not path.exists():
        raise FileNotFoundError(
            f"No allergen database at {path}. Run: python scripts/fetch_data.py"
        )

    records: list[AllergenRecord] = []
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            seq = clean_sequence(row.get("Sequence", ""))
            if len(seq) < config.MIN_DB_SEQ_LEN:
                continue
            protein_name = (row.get("Protein names") or "").strip()
            records.append(
                AllergenRecord(
                    accession=(row.get("Entry") or "").strip(),
                    entry_name=(row.get("Entry Name") or "").strip(),
                    protein_name=protein_name,
                    allergen_name=extract_allergen_name(protein_name),
                    organism=(row.get("Organism") or "").strip(),
                    sequence=seq,
                    source="UniProt KW-0020 (reviewed)",
                )
            )
    return dedupe(records)


def parse_fasta(text: str) -> list[QuerySequence]:
    """Parse FASTA text (or a bare sequence) into QuerySequence objects."""
    text = text.strip()
    if not text:
        return []
    if not text.startswith(">"):
        return [QuerySequence(name="query", sequence=clean_sequence(text))]

    out: list[QuerySequence] = []
    name: str | None = None
    chunks: list[str] = []
    for line in text.splitlines():
        if line.startswith(">"):
            if name is not None:
                out.append(QuerySequence(name, clean_sequence("".join(chunks))))
            name = line[1:].strip() or f"seq{len(out) + 1}"
            chunks = []
        else:
            chunks.append(line)
    if name is not None:
        out.append(QuerySequence(name, clean_sequence("".join(chunks))))
    return [s for s in out if s.sequence]


def dedupe(records: Iterable[AllergenRecord]) -> list[AllergenRecord]:
    """Drop exact duplicate sequences, keeping the first (best-annotated) one.

    Entries that carry a WHO/IUIS name sort first so the kept representative
    is the one we can describe to the user.
    """
    ordered = sorted(records, key=lambda r: (r.allergen_name == "", r.accession))
    seen: set[str] = set()
    kept: list[AllergenRecord] = []
    for r in ordered:
        if r.sequence in seen:
            continue
        seen.add(r.sequence)
        kept.append(r)
    return kept


# ----------------------------------------------------------------- caching
def build_cache(records: list[AllergenRecord]) -> None:
    """Write a FASTA + JSONL copy of the parsed DB for fast reuse."""
    with config.ALLERGEN_FASTA.open("w", encoding="utf-8") as fh:
        for r in records:
            desc = f"{r.allergen_name or r.protein_name} OS={r.organism}"
            fh.write(f">{r.accession}|{r.entry_name} {desc}\n")
            for i in range(0, len(r.sequence), 60):
                fh.write(r.sequence[i : i + 60] + "\n")

    with (config.DATA_DIR / "allergens.jsonl").open("w", encoding="utf-8") as fh:
        for r in records:
            fh.write(json.dumps(r.to_dict()) + "\n")


_DB_CACHE: list[AllergenRecord] | None = None


def load_allergen_db(refresh: bool = False) -> list[AllergenRecord]:
    """Load the allergen DB, parsing the TSV once per process."""
    global _DB_CACHE
    if _DB_CACHE is not None and not refresh:
        return _DB_CACHE

    jsonl = config.DATA_DIR / "allergens.jsonl"
    if jsonl.exists() and not refresh:
        with jsonl.open(encoding="utf-8") as fh:
            _DB_CACHE = [AllergenRecord(**json.loads(line)) for line in fh if line.strip()]
        return _DB_CACHE

    records = parse_uniprot_tsv()
    build_cache(records)
    _DB_CACHE = records
    return _DB_CACHE


def db_summary(records: list[AllergenRecord] | None = None) -> dict:
    records = records if records is not None else load_allergen_db()
    organisms = {r.organism for r in records}
    named = [r for r in records if r.allergen_name]
    lengths = sorted(len(r.sequence) for r in records)
    return {
        "n_sequences": len(records),
        "n_with_iuis_name": len(named),
        "n_organisms": len(organisms),
        "median_length": lengths[len(lengths) // 2] if lengths else 0,
        "min_length": lengths[0] if lengths else 0,
        "max_length": lengths[-1] if lengths else 0,
    }
