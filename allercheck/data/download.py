"""Fetch and cache the known-allergen reference database.

Primary source: UniProtKB entries carrying the "Allergen" keyword (KW-0020).
This is the only source with a stable, scriptable, no-registration API, so it
is the default. See README for how to layer AllergenOnline / COMPARE on top.
"""
from __future__ import annotations

import json
import re
import sys
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

from .. import config

UNIPROT_SEARCH = "https://rest.uniprot.org/uniprotkb/search"

# Fields give us metadata and the sequence in one pass, so no second fetch.
UNIPROT_FIELDS = ",".join(
    [
        "accession",
        "id",
        "protein_name",
        "organism_name",
        "protein_families",
        "cc_allergen",
        "length",
        "sequence",
    ]
)

DEFAULT_QUERY = "(keyword:KW-0020) AND (reviewed:true)"

_LINK_NEXT = re.compile(r'<(?P<url>[^>]+)>;\s*rel="next"')
_USER_AGENT = "AllerCheck/0.1 (research screening tool)"


def _request(url: str) -> tuple[str, str | None, int | None]:
    """GET a URL, returning (body, next_page_url, total_results)."""
    req = urllib.request.Request(url, headers={"User-Agent": _USER_AGENT})
    with urllib.request.urlopen(req, timeout=120) as resp:
        body = resp.read().decode("utf-8")
        link = resp.headers.get("Link", "") or ""
        total = resp.headers.get("x-total-results")
    m = _LINK_NEXT.search(link)
    return body, (m.group("url") if m else None), (int(total) if total else None)


def fetch_uniprot_allergens(
    query: str = DEFAULT_QUERY,
    out_path: Path | None = None,
    page_size: int = 500,
    force: bool = False,
    verbose: bool = True,
) -> Path:
    """Download the allergen subset as TSV, paging through all results.

    Cached: if the file already exists, nothing is re-downloaded unless
    ``force=True``.
    """
    out_path = Path(out_path or config.ALLERGEN_TSV)
    if out_path.exists() and not force:
        if verbose:
            print(f"[cache] {out_path} already present ({out_path.stat().st_size:,} bytes)")
        return out_path

    url = (
        f"{UNIPROT_SEARCH}?query={urllib.parse.quote(query)}"
        f"&fields={UNIPROT_FIELDS}&format=tsv&size={page_size}"
    )
    tmp = out_path.with_suffix(out_path.suffix + ".part")
    n_rows = 0
    total = None
    with tmp.open("w", encoding="utf-8") as fh:
        page = 0
        while url:
            body, url, page_total = _request(url)
            total = total or page_total
            lines = body.splitlines()
            if page == 0:
                fh.write(lines[0] + "\n")      # header once
            rows = lines[1:]
            n_rows += len(rows)
            fh.write("\n".join(rows) + ("\n" if rows else ""))
            page += 1
            if verbose:
                print(f"  page {page}: +{len(rows)} rows (total so far {n_rows}"
                      f"{f' of {total}' if total else ''})")
            if url:
                time.sleep(0.2)               # be polite to the API
    tmp.replace(out_path)

    _write_meta(
        {
            "source": "UniProtKB",
            "query": query,
            "fields": UNIPROT_FIELDS,
            "n_rows": n_rows,
            "reported_total": total,
            "downloaded_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "endpoint": UNIPROT_SEARCH,
        }
    )
    if verbose:
        print(f"[ok] wrote {n_rows:,} allergen entries to {out_path}")
    return out_path


def _write_meta(meta: dict) -> None:
    existing = {}
    if config.DB_META_JSON.exists():
        try:
            existing = json.loads(config.DB_META_JSON.read_text())
        except json.JSONDecodeError:
            existing = {}
    existing[meta["source"]] = meta
    config.DB_META_JSON.write_text(json.dumps(existing, indent=2))


def db_metadata() -> dict:
    """What is cached locally, and when it was fetched."""
    if not config.DB_META_JSON.exists():
        return {}
    try:
        return json.loads(config.DB_META_JSON.read_text())
    except json.JSONDecodeError:
        return {}


# urllib.parse is used inside fetch_uniprot_allergens; import late to keep the
# module import cheap for callers that only want db_metadata().
import urllib.parse  # noqa: E402


if __name__ == "__main__":  # pragma: no cover
    force = "--force" in sys.argv
    fetch_uniprot_allergens(force=force)
