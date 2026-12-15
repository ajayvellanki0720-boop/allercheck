#!/usr/bin/env python3
"""Download + cache the known-allergen reference database.

Usage:
    python scripts/fetch_data.py                # fetch if not cached
    python scripts/fetch_data.py --force        # re-download
    python scripts/fetch_data.py --summary      # just report what is cached
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from allercheck import config                                  # noqa: E402
from allercheck.data import download, loader                   # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--force", action="store_true", help="re-download even if cached")
    ap.add_argument("--summary", action="store_true", help="report cache state and exit")
    ap.add_argument("--query", default=download.DEFAULT_QUERY,
                    help="UniProt query (default: reviewed allergen-keyword entries)")
    args = ap.parse_args()

    if args.summary:
        meta = download.db_metadata()
        print(json.dumps(meta, indent=2) if meta else "Nothing cached yet.")
        if config.ALLERGEN_TSV.exists():
            print(json.dumps(loader.db_summary(), indent=2))
        return 0

    download.fetch_uniprot_allergens(query=args.query, force=args.force)
    records = loader.load_allergen_db(refresh=True)
    print("\nParsed database:")
    print(json.dumps(loader.db_summary(records), indent=2))
    print(f"\nFASTA cache: {config.ALLERGEN_FASTA}")
    named = [r for r in records if r.allergen_name][:5]
    if named:
        print("\nExample entries:")
        for r in named:
            print(f"  {r.accession:<10} {r.label}  [{len(r.sequence)} aa]")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
