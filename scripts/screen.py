#!/usr/bin/env python3
"""Screen a sequence against the cached allergen database.

Prints the fused 0-100 score and LOW/MEDIUM/HIGH band, the component
breakdown, and the evidence behind each signal.

Usage:
    python scripts/screen.py examples/ara_h_2.fasta
    python scripts/screen.py --seq MAKLTILVALALFLL...
    python scripts/screen.py --embeddings examples/ara_h_2.fasta
    echo ">x\\nMAKL..." | python scripts/screen.py -

The ESM-2 remote-homology layer is off by default because it needs torch and
transformers and a ~150 MB checkpoint. --embeddings turns it on.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from allercheck import config, screen                     # noqa: E402
from allercheck.data import loader                        # noqa: E402
from allercheck.data.models import ScreenResult           # noqa: E402
from allercheck.matchers import epitope                   # noqa: E402
from allercheck.matchers.index import get_index           # noqa: E402
from allercheck.scoring import fusion                      # noqa: E402

BAR = "-" * 72


def render(result: ScreenResult, top: int = 3, context: int = 0) -> str:
    q = result.query
    out = [BAR, f"QUERY  {q.name}   ({len(q.sequence)} aa)", BAR]

    breakdown = fusion.fuse(result)
    out.append(f"\n  SCORE  {breakdown.score:>5.1f} / 100      {breakdown.band}")
    for c in breakdown.components:
        if c.available:
            out.append(f"         {c.name:<10} {c.subscore:>5.1f}  (weight {c.weight:.2f})"
                       f"  {c.explanation}")
        else:
            out.append(f"         {c.name:<10}     -  unavailable, weight dropped"
                       f"  {c.explanation}")

    out.append(f"\n80-mer identity screen  (>{config.IDENTITY_THRESHOLD:.0%} over "
               f"{config.WINDOW_SIZE} aa)")
    if not result.window_hits:
        out.append("  no window cleared the threshold")
    for hit in result.window_hits[:top]:
        a = hit.allergen
        out.append(
            f"\n  {hit.identity_pct:>5.1f}%  {a.label}"
            f"\n         accession {a.accession}  ({a.source})  {a.url}"
            f"\n         query    {hit.query_start + 1:>5}-{hit.query_end}"
            f"   allergen {hit.subject_start + 1:>5}-{hit.subject_end}"
        )
        for i in range(0, config.WINDOW_SIZE, 60):
            out.append(f"\n           query  {hit.query_segment[i:i + 60]}")
            out.append(f"                  {hit.alignment_markup[i:i + 60]}")
            out.append(f"           {a.accession[:7]:<7}{hit.subject_segment[i:i + 60]}")
    if len(result.window_hits) > top:
        out.append(f"\n  ... and {len(result.window_hits) - top} more allergen(s) over threshold")

    for k in (config.EPITOPE_K_STRICT, config.EPITOPE_K_LOOSE):
        raw = [h for h in result.epitope_hits if h.k == k]
        hits = epitope.collapse_runs(raw)
        out.append(f"\nExact {k}-mer or longer matches: {len(hits)} shared stretch(es)"
                   f"  [{len(raw)} raw {k}-mer hits]")
        for h in hits[:top]:
            shown = h.kmer if len(h.kmer) <= 40 else h.kmer[:37] + "..."
            out.append(f"  {len(h.kmer):>3} aa  {shown}"
                       f"\n         query {h.query_start + 1}-{h.query_start + len(h.kmer)}"
                       f"  ->  {h.allergen.label}"
                       f" position {h.subject_start + 1}-{h.subject_start + len(h.kmer)}")
        if len(hits) > top:
            out.append(f"  ... and {len(hits) - top} more stretch(es)")

    if result.notes:
        out.append("\nNotes")
        out.extend(f"  - {n}" for n in result.notes)

    out.append(
        "\nThis is a screening flag, not a clinical diagnosis. Sequence similarity to a\n"
        "known allergen is a reason for further testing, not evidence that this protein\n"
        "causes allergy; and no similarity is not evidence that it is safe."
    )
    return "\n".join(out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("path", nargs="?", help="FASTA file, or - for stdin")
    ap.add_argument("--seq", help="raw amino-acid sequence")
    ap.add_argument("--top", type=int, default=3, help="evidence rows to show (default 3)")
    ap.add_argument("--embeddings", action="store_true",
                    help="enable the ESM-2 remote-homology layer "
                         "(needs torch + transformers, downloads ~150 MB once)")
    args = ap.parse_args()

    if args.seq:
        text = args.seq
    elif args.path == "-":
        text = sys.stdin.read()
    elif args.path:
        text = Path(args.path).read_text(encoding="utf-8")
    else:
        ap.error("give a FASTA path, - for stdin, or --seq")

    queries = loader.parse_fasta(text)
    if not queries:
        print("No sequence found in input.", file=sys.stderr)
        return 1

    index = get_index()
    print(f"Reference set: {index.n_records:,} allergen sequences, "
          f"{index.n_residues:,} residues\n")

    embedding_index = None
    if args.embeddings:
        from allercheck.embed import esm_index as esm

        try:
            embedding_index = esm.EmbeddingIndex.build(index.records)
        except (RuntimeError, ImportError) as exc:
            print(f"Embedding layer unavailable ({exc}); continuing without it.\n",
                  file=sys.stderr)

    for qs in queries:
        result = screen.screen_sequence(qs, index=index,
                                        embedding_index=embedding_index)
        print(render(result, top=args.top))
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
