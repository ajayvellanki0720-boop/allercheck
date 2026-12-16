#!/usr/bin/env python3
"""Bake the allergen reference set into the website, so the browser version
needs no third-party request at all.

Without this, docs/try/ falls back to fetching UniProt live from the visitor's
browser, which works but depends on UniProt being reachable and sending
permissive CORS headers. Running this once and committing the result makes the
site self-contained and pins it to a known reference set.

Usage:
    python scripts/fetch_data.py        # first, to cache the download
    python scripts/build_web_db.py
    git add docs/try/data && git commit -m "Bundle allergen reference set"
"""
from __future__ import annotations

import argparse
import json
import shutil
import sys
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from allercheck import config                      # noqa: E402
from allercheck.data import download, loader       # noqa: E402

WEB_DATA = ROOT / "docs" / "try" / "data"

# The worked examples the site offers, fetched by accession.
EXAMPLE_ACCESSIONS = ["Q6PSU2", "P04406", "P02236", "P02754"]


def build_tsv(force: bool = False) -> int:
    """Copy the cached UniProt TSV into the site, trimmed to what the page uses."""
    if not config.ALLERGEN_TSV.exists():
        raise SystemExit(
            f"No cached download at {config.ALLERGEN_TSV}.\n"
            "Run `python scripts/fetch_data.py` first."
        )
    WEB_DATA.mkdir(parents=True, exist_ok=True)
    dest = WEB_DATA / "allergens.tsv"
    shutil.copyfile(config.ALLERGEN_TSV, dest)

    records = loader.load_allergen_db(refresh=True)
    size_mb = dest.stat().st_size / 1e6
    print(f"[ok] {dest.relative_to(ROOT)}  {size_mb:.1f} MB, "
          f"{len(records):,} entries after dedupe")

    meta = download.db_metadata().get("UniProtKB", {})
    (WEB_DATA / "meta.json").write_text(json.dumps({
        "query": meta.get("query"),
        "downloaded_utc": meta.get("downloaded_utc"),
        "bundled_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "n_entries": len(records),
    }, indent=2))
    return len(records)


def build_examples() -> None:
    """Cache the demo sequences next to the site, so examples load instantly."""
    WEB_DATA.mkdir(parents=True, exist_ok=True)
    for acc in EXAMPLE_ACCESSIONS:
        dest = WEB_DATA / f"{acc}.fasta"
        if dest.exists():
            print(f"[cache] {dest.name}")
            continue
        url = f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
        req = urllib.request.Request(url, headers={"User-Agent": "AllerCheck/0.1"})
        try:
            with urllib.request.urlopen(req, timeout=60) as resp:
                dest.write_bytes(resp.read())
            print(f"[ok]    {dest.name}")
        except Exception as exc:                       # noqa: BLE001
            print(f"[fail]  {dest.name}: {exc}", file=sys.stderr)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--skip-examples", action="store_true")
    args = ap.parse_args()

    n = build_tsv()
    if not args.skip_examples:
        build_examples()

    print(f"\nBundled {n:,} allergen sequences into {WEB_DATA.relative_to(ROOT)}/.")
    print("Commit that directory and the site stops depending on UniProt at page load.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
