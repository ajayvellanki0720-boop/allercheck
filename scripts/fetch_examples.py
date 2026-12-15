#!/usr/bin/env python3
"""Download the demo sequences by UniProt accession into examples/.

Nothing is hardcoded: each sequence is fetched from UniProt so the demo is
reproducible and the provenance is a real accession, not a paste.
"""
from __future__ import annotations

import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
EXAMPLES = ROOT / "examples"

# accession -> (filename, why this case is in the demo)
CASES: dict[str, tuple[str, str]] = {
    # 1. True positive: a major peanut allergen, 2S albumin family.
    "Q6PSU2": ("ara_h_2.fasta", "Ara h 2, major peanut allergen (positive control)"),
    # 2. True negative: a human housekeeping enzyme, no allergen annotation.
    "P04406": ("human_gapdh.fasta", "Human GAPDH, housekeeping enzyme (negative control)"),
    # 3. Novel food protein: soy leghemoglobin, made by precision fermentation
    #    in Pichia pastoris and used as the heme in plant-based meat.
    "P02236": ("soy_leghemoglobin.fasta", "Soy leghemoglobin C2 (novel precision-fermentation protein)"),
    # 4. Novel-but-familiar: beta-lactoglobulin, the animal-free whey protein
    #    made by precision fermentation. Also known allergen Bos d 5.
    "P02754": ("beta_lactoglobulin.fasta", "Bovine beta-lactoglobulin / Bos d 5 (fermentation-made whey)"),
}


def fetch(accession: str) -> str:
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.fasta"
    req = urllib.request.Request(url, headers={"User-Agent": "AllerCheck/0.1"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read().decode("utf-8")


def main() -> int:
    EXAMPLES.mkdir(exist_ok=True)
    for acc, (fname, why) in CASES.items():
        dest = EXAMPLES / fname
        if dest.exists():
            print(f"[cache] {fname}")
            continue
        try:
            dest.write_text(fetch(acc), encoding="utf-8")
            print(f"[ok]    {fname}  ({acc}) - {why}")
        except Exception as exc:                     # noqa: BLE001
            print(f"[fail]  {fname}  ({acc}): {exc}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
