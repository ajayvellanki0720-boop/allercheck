# AllerCheck

Allergenicity screening for novel proteins — cultured meat, precision fermentation,
engineered enzymes.

Paste a protein sequence, get a 0–100 risk score with a LOW / MEDIUM / HIGH band,
and see the evidence behind it: which known allergen it resembles, the aligned
region, the percent identity, and the source accession.

> **This is a screening flag, not a clinical diagnosis and not a regulatory
> determination.** A HIGH score means "this resembles a known allergen enough to
> deserve testing". A LOW score is **not** a safety claim. Read
> [Limitations](#limitations) before you trust any number this produces.

---

## Why this exists

Novel food proteins are arriving faster than the tools to screen them. The
regulatory bioinformatics screen (Codex Alimentarius 2003, EFSA GMO panel) is
well defined but awkward to run: the curated allergen databases sit behind
registration, and the output is an alignment dump rather than an answer. For a
team shipping a precision-fermentation protein, the first question — *does this
look like anything that makes people sick?* — has no good open answer.

AllerCheck is that first-pass answer, with its working shown.

## Run it without installing anything

**[Open the browser version](https://ajayvellanki0720-boop.github.io/allercheck/try/)** —
paste a sequence, get the score and the evidence. The rule-based screen is ported to
JavaScript and runs entirely in the page: no server, no account, and the sequence you
paste is never uploaded anywhere.

The browser version covers signals 1 and 2 (the 80-mer identity rule and exact k-mer
matching). The ESM-2 embedding layer is local-only — a 150 MB model download is not a
"no install" experience, so the web version omits it rather than pretending otherwise,
and says so in its score breakdown.

`tests/test_engine.mjs` re-runs the Python suite's assertions against the JavaScript
port (`node --test tests/test_engine.mjs`), so the two implementations cannot drift
apart silently. Writing it caught three real divergences: dropped versus masked
non-standard residues, and two rounding disagreements.

## Install locally

```bash
git clone https://github.com/<owner>/allercheck.git
cd allercheck
pip install -r requirements.txt
```

Python 3.11+. The rule-based screen needs only numpy; the embedding layer is
optional and asks for torch separately.

## Quick start

```bash
# 1. Download and cache the reference allergen set (~2-3 MB, once)
python scripts/fetch_data.py

# 2. Download the demo sequences
python scripts/fetch_examples.py

# 3. Screen something from the command line
python scripts/screen.py examples/ara_h_2.fasta

# 4. Or use the UI
streamlit run app/streamlit_app.py
```

## The data

**Reference allergen set: the UniProtKB allergen-keyword subset.**

```
https://rest.uniprot.org/uniprotkb/search
  ?query=(keyword:KW-0020) AND (reviewed:true)
  &fields=accession,id,protein_name,organism_name,protein_families,cc_allergen,length,sequence
  &format=tsv
```

`scripts/fetch_data.py` pages through this, caches the TSV, and records the
query and timestamp in `data/db_meta.json` so any result can be traced to the
exact reference set that produced it. Entries shorter than 30 aa are dropped and
exact duplicate sequences collapse to one representative, preferring the entry
that carries a WHO/IUIS allergen name so the UI has something to call it.

UniProt was chosen because it is the only source with a stable, scriptable,
no-registration API — the demo reproduces on anyone's laptop. The trade-off is
coverage: it is **not** the curated regulatory set. Two better reference sets
exist and both need a manual download:

| Source | Where | Access |
|---|---|---|
| **AllergenOnline** (FARRP, Univ. of Nebraska) | [allergenonline.org](http://www.allergenonline.org/) → Database → FASTA | free registration, manual download |
| **COMPARE** | [comparedatabase.org](https://comparedatabase.org/) → Database → current-year FASTA | free, browser-only download |

To use either, drop the FASTA into `data/raw/` and extend `loader.py` with a
parser for it. The `AllergenRecord.source` field exists so mixed-provenance
results stay attributable.

## Method

Three signals, combined into one score. Every number traces back to a piece of
evidence you can check by hand.

### 1. The 80-mer identity screen (the regulatory rule)

Codex Alimentarius and EFSA ask for a sliding window of 80 amino acids scanned
against known allergens; a window with **>35% identity** flags possible
cross-reactivity. AllerCheck implements this as a vectorised diagonal scan:
every 80-residue window of the query against every 80-residue window of every
database entry, at every alignment offset.

Two deliberate properties:

- **It is ungapped.** The official screen uses gapped local alignment
  (FASTA/BLAST). Ungapped scanning finds every ungapped match but can
  under-report homology that only lines up once a gap is opened. AllerCheck is
  therefore *conservative* on this axis — it will miss things, not invent them.
  This is the main place it departs from the regulatory procedure.
- **No window may straddle two database entries**, and non-standard residues
  (X, B, Z, U, O) never count as an identity match.

### 2. Exact shared stretches (the IgE epitope proxy)

The Codex tree also asks for an exact match of 6+ contiguous residues.
That criterion is very noisy — with ~10⁶ residues in the reference set, short
exact matches arise constantly. So AllerCheck:

- reports **8-mers** (genuinely surprising: ~0.01 expected by chance) and
  **6-mers** (usually noise) separately,
- prints, alongside the 6-mer count, **how many you would expect by chance**
  for a query of that length against a database of that size,
- collapses overlapping hits into maximal shared stretches, so a 20-residue
  shared region is reported as one finding rather than thirteen,
- and weights 6-mer-only evidence at almost nothing in the score.

### 3. ESM-2 embeddings (remote homology)

The identity rule only sees homology that survives as literal residue matches.
Proteins can share a fold, a surface and cross-reactive epitopes well below that
threshold. AllerCheck embeds sequences with **ESM-2
`esm2_t12_35M_UR50D`** — 12 layers, 480-dim, ~35M parameters, ~150 MB, the
smallest checkpoint whose embeddings still separate protein families usefully —
and searches the embedded reference set for nearest neighbours.

Vectors are mean-pooled over real residue positions only (BOS/EOS and padding
masked out) and L2-normalised, so cosine similarity is an exact dot product.
There is **no FAISS**: a few thousand vectors are faster and exact as a plain
matrix multiply. FAISS would only earn its place past ~10⁶ vectors.

**Calibration.** A raw cosine similarity is not interpretable — embedding space
is not uniformly occupied and amino-acid composition alone inflates similarity.
So for every query, AllerCheck also embeds 16 **shuffled copies of that same
query**. Shuffling destroys sequence order while preserving composition exactly,
which yields a per-query null: *how close does something with exactly this
composition get to the allergen set by chance?* The reported signal is how many
standard deviations the real sequence sits above its own null. A
composition-biased sequence therefore does not automatically look alarming.

The floor is set at 3 SD rather than 2, because the null is estimated from only
16 samples and its standard deviation is itself noisy.

### Fusion

```
final = strongest + (1 - strongest/100) × 0.5 × mean(other signals)
```

where each signal's sub-score is scaled by its trust weight (identity 0.50,
embedding 0.30, epitope 0.20, expressed relative to the most trusted).

The score is the **strongest single signal, raised as the others agree**.
Agreement raises confidence but is never required, because any one of these
screens can be the only one that fires for a genuine homolog. Consequences:

- Clearing the regulatory >35% threshold on its own lands in **MEDIUM, never
  LOW**. That is the one hard commitment the score makes.
- Epitope evidence alone **cannot reach HIGH** — a shared exact stretch with no
  window homology is suggestive, not damning.
- If the embedding layer is off, its weight is **dropped**, not counted as zero,
  so the score does not silently sag.

Bands: **LOW** ≤ 33, **MEDIUM** ≤ 66, **HIGH** > 66.

There is deliberately **no fitted model here and no training set.** A trained
classifier would look more impressive and mean less: there is no credible
labelled negative set for "proteins confirmed not to be allergens", so any
reported accuracy would be an artifact of how the negatives were assembled. This
is a transparent rubric instead, and you can disagree with any constant in
`config.py` and `scoring/fusion.py` and change it.

## Limitations

Read these before quoting a score to anyone.

1. **A LOW score is not a safety claim.** A genuinely novel protein with no
   relative in the reference set scores LOW *by construction*. That is exactly
   the blind spot this tool cannot see past, and it is the case novel-food
   screening cares most about. Sequence similarity screening answers "does this
   look like a known allergen", never "is this safe".
2. **Sequence similarity is not allergenicity.** Cross-reactivity depends on
   conformational epitopes, digestive stability, dose, route of exposure, the
   food matrix and the individual. None of that is in a sequence.
3. **The reference set is not the regulatory one.** The UniProt
   allergen-keyword subset misses entries that AllergenOnline and COMPARE
   contain. Anything absent from the reference set cannot be matched.
4. **The identity scan is ungapped** (see above), so it under-reports
   gap-dependent homology.
5. **The 6-mer criterion is mostly noise** and is reported with its chance
   expectation for that reason.
6. **The embedding signal is calibrated, not validated.** The shuffle-null makes
   scores comparable across queries. It does not establish that embedding
   proximity predicts cross-reactivity; that would need a labelled benchmark
   this project does not have.
7. **The score's constants are reasoned, not fitted.** They encode judgement
   about which evidence deserves weight. They are not measured from outcomes.
8. **No clinical or regulatory standing whatsoever.** This does not substitute
   for the serum IgE testing, digestibility assays or regulatory review that an
   actual novel-food submission requires.

## Demo cases

`scripts/fetch_examples.py` pulls these by accession, so nothing is hardcoded
and every demo sequence traces to a real database entry.

| File | Accession | Role |
|---|---|---|
| `ara_h_2.fasta` | Q6PSU2 | Major peanut allergen Ara h 2 — positive control |
| `human_gapdh.fasta` | P04406 | Human GAPDH housekeeping enzyme — negative control |
| `soy_leghemoglobin.fasta` | P02236 | Soy leghemoglobin C2 — the precision-fermentation heme protein in plant-based meat |
| `beta_lactoglobulin.fasta` | P02754 | Bovine β-lactoglobulin / Bos d 5 — the animal-free whey protein, and a known allergen |

## Project layout

```
allercheck/
  allercheck/
    config.py              paths and every tunable constant
    data/
      models.py            AllergenRecord, QuerySequence, WindowHit, EpitopeHit, ScreenResult
      download.py          paged UniProt fetch, cached, provenance recorded
      loader.py            TSV -> records, dedupe, caching, FASTA input parsing
    matchers/
      index.py             encoded concatenated DB, shared by both matchers
      window.py            the 80-mer identity scan
      epitope.py           exact 6/8-mer matching + run collapsing
    embed/
      esm_index.py         ESM-2 embedding, cached vectors, calibrated NN search
    scoring/
      fusion.py            sub-scores, fusion rule, banding, caveats
    screen.py              top-level pipeline
  app/streamlit_app.py     local UI with highlighted risky regions
  docs/
    index.html             the project page (GitHub Pages)
    try/                   the zero-install browser version
      engine.js            the screen, ported to JavaScript
      worker.js            runs it off the main thread
      data.js              bundled reference set, or live UniProt fetch
      app.js               UI
  scripts/                 fetch_data.py, fetch_examples.py, screen.py, build_web_db.py
  tests/                   61 Python tests + 37 JavaScript tests, all offline
```

## Tests

```bash
python -m pytest tests/ -q          # 61 Python tests
node --test tests/test_engine.mjs   # 37 JavaScript tests
```

All offline. They pin the arithmetic of the regulatory rule rather
than asserting anything biological: that 28/80 fails and 29/80 passes, that no
window straddles two database entries, that unknown residues never count as
matches, that random sequences do not clear the threshold, that the chunked scan
agrees with the unchunked one, and that clearing the threshold is never banded
LOW. The embedding layer is tested against an injected stub embedder, so the
calibration and caching logic is covered without downloading weights.

### Validation status

Honesty about the build, matching the honesty the tool asks of its users.

**Verified on 2026-12-16**, the first end-to-end run on real data (macOS,
Apple silicon, CPU only; Python 3.13.18, NumPy 2.5.5, PyTorch 2.15.0,
Transformers 5.27.1):

- The reference set was downloaded live from UniProtKB: 1,026 reviewed entries,
  **922** after deduplication and the 30 aa filter, 225,314 residues, 280
  organisms, median length 169 aa.
- The **real ESM-2 weights were loaded** and embedded the full reference set.
  Index build took 137 s on CPU and caches to 1.77 MB.
- **The acceptance test passes.** Ara h 2 returns 100.0% identity against
  Ara h 2 (Q6PSU2), score 100.0, band **HIGH**.
- Rule-based screens of the four demo sequences took 0.30–0.65 s each; 1.10 s
  with the embedding layer active.

**Still not verified:**

- No evaluation against any labelled benchmark, and by design there is no
  fitted model to evaluate. No accuracy, sensitivity or specificity figure is
  claimed anywhere, and none should be inferred from the demo cases.
- Two of the four demo cases (Ara h 2, β-lactoglobulin) are **in** the
  reference set, so their 100% hits are self-matches. They show the pipeline is
  correctly wired, not that it detects homology it has not already memorised.
- The embedding signal is calibrated, not validated: the shuffle null makes
  scores comparable across queries, but nothing here establishes that embedding
  proximity predicts cross-reactivity.
- **The browser version has not been run against real data.** It was driven end
  to end in headless Chrome against a *synthetic* reference set only: positive
  case 100/HIGH with alignment and highlighting rendered, negative case LOW, and
  the no-database path failing with a readable message. The figures above are
  from the Python pipeline, not from it.
- **Whether a browser can fetch UniProt directly is unverified** — the
  live-fetch fallback in `docs/try/data.js` has never made a successful request.
  Run `python scripts/build_web_db.py` and commit `docs/try/data/` to make the
  site self-contained and sidestep the question. Do that before the demo.

To reproduce, run `python scripts/fetch_data.py` then
`python scripts/screen.py examples/ara_h_2.fasta` (add `--embeddings` for the
ESM-2 layer, which needs `pip install torch transformers`).

## Paper

A tool paper describing the method is in [`paper/`](paper/) — LaTeX source,
bibliography and figures, all generated from the 2026-12-16 run.

## Licence

MIT for the code. The reference data is UniProtKB, distributed under
[CC BY 4.0](https://www.uniprot.org/help/license).
