# AllerCheck — 2-minute demo video script

**Target runtime:** 2:00. **Narration:** ~290 words at a relaxed 145 wpm, which
leaves room to breathe between beats. Timings are cumulative.

**Before you record:** run the real pipeline once and replace every number
marked `[VERIFY]` with what your screen actually shows. The script is built so
the honest numbers fit wherever they land — do not read a number you have not
seen on your own screen.

```bash
python scripts/fetch_data.py
python scripts/fetch_examples.py
streamlit run app/streamlit_app.py
```

---

## 0:00 – 0:14 · The problem

> **On screen:** headlines or product shots — cultured meat, precision-fermentation
> dairy, an engineered enzyme. Fast cuts. No UI yet.

**Narration**

"Precision fermentation and cultured meat are putting proteins into food that
have never been in the human diet before. Every one of them raises the same
question first: could this make someone allergic?"

---

## 0:14 – 0:28 · The gap

> **On screen:** the AllergenOnline registration page, then a raw BLAST
> alignment dump. Let both look as unwelcoming as they are.

**Narration**

"There is a regulatory answer — an eighty-residue sliding window, thirty-five
percent identity to a known allergen. But the databases need registration, and
the output is an alignment dump, not an answer. So we built AllerCheck."

---

## 0:28 – 0:42 · Positive control

> **On screen:** the AllerCheck UI. Paste **Ara h 2**. Click Screen. Let the
> score land on camera — don't cut to it.

**Narration**

"Start with something we know. Ara h 2, the major peanut allergen. AllerCheck
scores it [VERIFY: ~100] out of 100, HIGH — and tells you why: it matched Ara h
2 itself, at [VERIFY]% identity."

---

## 0:42 – 0:54 · Negative control

> **On screen:** paste **human GAPDH**. Screen. Hold on the LOW band.

**Narration**

"Now a human housekeeping enzyme — GAPDH, in every cell in your body.
[VERIFY: LOW, score]. Nothing in the reference set resembles it. The tool is
not just saying yes to everything."

---

## 0:54 – 1:24 · The real demo

> **On screen:** paste the **novel precision-fermentation protein**. Screen.
> Then slow down: zoom the highlighted sequence, scroll to the alignment, and
> let the viewer read the shaded region and the percent identity. This is the
> shot the whole video exists for — give it a full ten seconds of silence if it
> earns it.

**Narration**

"Here is what we actually built it for. This is a protein made by precision
fermentation — nothing you would screen by eye."

*(beat)*

"AllerCheck flags [VERIFY: the band], and points straight at the region: these
residues, right here, resemble [VERIFY: the matched allergen] at [VERIFY]%
identity over the eighty-residue window. You can read the alignment yourself and
disagree with it. That's the point — the evidence is the product, not the
number."

---

## 1:24 – 1:42 · How

> **On screen:** the score breakdown panel, with the three components visible.

**Narration**

"Three signals. The regulatory identity rule. Exact shared stretches, as a proxy
for IgE epitopes. And ESM-2 embeddings, to catch resemblance too remote for the
identity rule to see — calibrated against shuffled copies of the same sequence,
so amino-acid composition alone can't raise a false alarm."

---

## 1:42 – 2:00 · The honest close

> **On screen:** the limitations section. Hold on "a LOW score is not a safety
> claim" long enough to read it.

**Narration**

"And the part that matters most: this is a screening flag, not a diagnosis. A
high score means test this. A low score is *not* a safety claim — a truly novel
protein with no relative in the database scores low by construction, and that is
exactly the blind spot sequence screening cannot see past. We put that on the
front page, because a screening tool that oversells itself is worse than no tool
at all."

> **Final card:** AllerCheck · the repo URL · "screening flag, not a diagnosis"

---

## Production notes

- **Do not speed up the screening run.** Real latency is a feature here: it
  shows the computation is happening on a laptop, with no API behind it.
- **Record at 1920×1080**, browser zoom ~125% so the monospace alignment is
  readable when the video is compressed.
- **Dark or light** — the UI follows the system theme; light reads better on a
  projector.
- The 0:54 beat is the one judges remember. If you are over time, cut from the
  "How" section, never from the demo or the close.
- If the novel protein comes back LOW on a real run, **say so in the video** and
  use it as the limitations example instead. A demo that admits its headline
  case didn't fire is more persuasive than one that quietly swaps in a sequence
  that did. The script's 1:42 beat already carries that argument.
