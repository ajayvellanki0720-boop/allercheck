# AllerCheck paper — proposed outline

**Working title:** AllerCheck: a transparent, open-source first-pass allergenicity
screen for novel food proteins

**Format:** short methods/tool preprint, ~3,000–3,500 words, 2 figures, 1 table.
**Venue:** bioRxiv (Bioinformatics category) as the primary post. If it is to go to
a journal afterwards, the natural fits are *Bioinformatics* (Application Note,
2 pages, very terse) or *BMC Bioinformatics* (Software article, roomier). An
Application Note is the better match for what exists today; it does not demand a
benchmark, only a working, documented tool.

## Sections

1. **Abstract** (~200 words). The gap: regulatory allergenicity screening is well
   specified but the curated databases need registration and the output is an
   alignment dump. AllerCheck: three signals, one traceable score, open data path.
   States plainly that it is a screening flag, not a determination.

2. **Introduction** (~600 words)
   - Novel protein sources (precision fermentation, cultured meat, engineered
     enzymes) are reaching market faster than screening practice.
   - Codex Alimentarius (2003) / EFSA GMO panel bioinformatics criteria: the
     >35%-identity-over-80-residues window rule and the 6-contiguous-residue rule.
   - Why the existing route is awkward: AllergenOnline and COMPARE both require a
     manual, registration-gated download; output is not an answer.
   - What AllerCheck contributes: an open, reproducible, provenance-recorded
     pipeline that returns a banded score with its evidence attached.

3. **Methods** (~1,200 words — the core of the paper)
   - 3.1 Reference set. UniProtKB `KW-0020` reviewed subset; exact query recorded
     with timestamp in `db_meta.json`; dedupe and length filter rules. Honest
     statement that this is **not** the regulatory curated set.
   - 3.2 Window identity screen. Vectorised ungapped diagonal scan; all offsets;
     no window straddles two entries; non-standard residues never match.
     Ungapped vs gapped stated as the principal departure, and as conservative.
   - 3.3 Exact shared stretches. 8-mers vs 6-mers reported separately, with the
     analytic chance expectation for a query of length L against a database of N
     residues; overlapping hits collapsed into maximal stretches.
   - 3.4 Embedding layer. ESM-2 `esm2_t12_35M_UR50D`, masked mean pooling,
     L2-normalised, exact matmul search. **The per-query shuffle null** (16
     composition-preserving shuffles, z-floor 3.0) — this is the most
     publishable single idea in the project and deserves its own paragraph and a
     figure.
   - 3.5 Fusion and banding. The rule, the weights, the two hard commitments
     (>35%/80aa never LOW; epitope evidence alone cannot reach HIGH), and the
     explicit argument for a transparent rubric over a fitted classifier — no
     credible labelled negative set exists, so a reported accuracy would be an
     artifact of how negatives were assembled.

4. **Implementation and availability** (~250 words). Python 3.11+, numpy-only for
   the rule-based screen, optional torch; CLI and Streamlit UI; 61 offline tests
   that pin the arithmetic of the regulatory rule; MIT licence; repo and Pages URL.

5. **Demonstration** (~500 words) — *content depends on the open question below.*
   Four traceable cases: Ara h 2 (positive control), human GAPDH (negative
   control), soy leghemoglobin and bovine β-lactoglobulin (the two real
   precision-fermentation proteins). Reported as worked examples with their
   evidence, explicitly **not** as a benchmark.

6. **Limitations** (~500 words). Lifted largely from the README, which already
   states them well: LOW is not a safety claim and is the exact blind spot novel
   foods care about; sequence similarity is not allergenicity; the reference set
   is not the regulatory one; the scan is ungapped; the 6-mer criterion is noise;
   the embedding signal is calibrated but not validated; the constants are
   reasoned, not fitted; no clinical or regulatory standing.

7. **Conclusion / future work** (~200 words). Gapped alignment, COMPARE and
   AllergenOnline ingestion, and the labelled-benchmark problem as the honest
   open research question.

## Figures

- **Fig. 1** Pipeline schematic: query → three signals → fusion → banded score
  with evidence.
- **Fig. 2** The shuffle-null calibration: real-sequence similarity against its
  own 16-shuffle null distribution, for a homolog and for a non-homolog.

Both figures need a real run to be honest. Figure 2 in particular cannot be drawn
from the stub embedder.

## What the paper cannot claim

No accuracy, sensitivity, specificity, ROC curve or benchmark comparison. Nothing
has yet been run against the real UniProt download or real ESM-2 weights. Any such
number would have to come from a run that has not happened. The paper either
reports a real demonstration run or states openly that validation is pending — it
will not contain invented numbers.
