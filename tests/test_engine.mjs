/**
 * Browser-engine tests: the same assertions the Python suite makes, re-run
 * against docs/try/engine.js. If the JS port ever drifts from the Python
 * implementation, these fail.
 *
 *   node --test tests/test_engine.mjs
 */
import { test } from "node:test";
import assert from "node:assert/strict";

import {
  STANDARD_AA,
  WINDOW_SIZE,
  BAND_LOW_MAX,
  BAND_MEDIUM_MAX,
  bandFor,
  buildIndex,
  chanceExpectation,
  cleanSequence,
  collapseRuns,
  encode,
  findEpitopeMatches,
  fuse,
  parseFasta,
  scanWindows,
  screenSequence,
} from "../docs/try/engine.js";

// A small deterministic PRNG so the tests never flake.
function mulberry32(seed) {
  return function () {
    seed |= 0;
    seed = (seed + 0x6d2b79f5) | 0;
    let t = Math.imul(seed ^ (seed >>> 15), 1 | seed);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

function randSeq(n, seed) {
  const rnd = mulberry32(seed);
  let s = "";
  for (let i = 0; i < n; i++) s += STANDARD_AA[Math.floor(rnd() * STANDARD_AA.length)];
  return s;
}

function makeDb(...sequences) {
  return sequences.map((sequence, i) => ({
    accession: `TEST${String(i).padStart(3, "0")}`,
    entryName: `TEST${i}_SYN`,
    proteinName: `Synthetic entry ${i}`,
    allergenName: `Syn t ${i}`,
    organism: "Syntheticus testus",
    sequence,
    source: "synthetic",
  }));
}

const idx = (...seqs) => buildIndex(makeDb(...seqs));

// ------------------------------------------------------------- parsing
test("clean sequence masks non-standard residues", () => {
  assert.equal(cleanSequence(" ma kl\nti l "), "MAKLTIL");
  assert.equal(cleanSequence("MAKL*TIL"), "MAKLXTIL");
  assert.equal(cleanSequence("MAKBZU"), "MAKXXX");
});

test("parse multi-record FASTA", () => {
  const seqs = parseFasta(">one desc here\nMAKL\nTIL\n>two\nQQWE");
  assert.deepEqual(seqs.map((s) => s.name), ["one desc here", "two"]);
  assert.equal(seqs[0].sequence, "MAKLTIL");
});

test("parse bare sequence", () => {
  const seqs = parseFasta("makltil\nqqwe");
  assert.equal(seqs.length, 1);
  assert.equal(seqs[0].sequence, "MAKLTILQQWE");
  assert.equal(seqs[0].name, "query");
});

test("encoding separates unknown from real residues", () => {
  const codes = encode("MAXK");
  assert.equal(codes[2], 0);
  assert.notEqual(codes[0], 0);
  assert.notEqual(codes[3], 0);
});

test("database entries under the minimum length are dropped", () => {
  const index = idx(randSeq(200, 1), "MAKLTILVAL");
  assert.equal(index.records.length, 1);
});

// --------------------------------------------------- 80-mer identity rule
test("identical sequence is 100 percent", () => {
  const seq = randSeq(120, 2);
  const hits = scanWindows(seq, idx(seq));
  assert.ok(hits.length > 0);
  assert.equal(hits[0].identity, 1);
  assert.equal(hits[0].querySegment, hits[0].subjectSegment);
  assert.ok(/^\|+$/.test(hits[0].alignmentMarkup));
});

test("threshold is strictly greater than 35 percent", () => {
  const base = randSeq(80, 7);
  const subjectWith = (m) => {
    let out = "";
    for (let i = 0; i < base.length; i++) {
      if (i < m) out += base[i];
      else out += [...STANDARD_AA].find((c) => c !== base[i]);
    }
    return out;
  };
  assert.equal(scanWindows(base, idx(subjectWith(28))).length, 0, "35.0% must not pass");
  const hits = scanWindows(base, idx(subjectWith(29)));
  assert.ok(hits.length > 0);
  assert.equal(hits[0].identityPct, 36.3);
});

test("sequence shorter than the window yields nothing", () => {
  assert.equal(scanWindows(randSeq(79, 3), idx(randSeq(200, 4))).length, 0);
});

test("unknown residues never count as identity", () => {
  const seq = randSeq(100, 5);
  const masked = "X".repeat(100);
  assert.equal(scanWindows(masked, idx(seq)).length, 0);
  assert.equal(scanWindows(seq, idx(masked)).length, 0);
});

test("reported coordinates point at the real region", () => {
  const motif = randSeq(80, 11);
  const query = randSeq(40, 12) + motif + randSeq(30, 13);
  const subject = randSeq(55, 14) + motif + randSeq(25, 15);
  const hits = scanWindows(query, idx(subject));
  assert.equal(hits[0].identity, 1);
  assert.equal(hits[0].queryStart, 40);
  assert.equal(hits[0].subjectStart, 55);
  assert.equal(query.slice(hits[0].queryStart, hits[0].queryEnd), motif);
});

test("no window straddles two database entries", () => {
  const seq = randSeq(80, 21);
  const hits = scanWindows(seq, idx(seq.slice(0, 40) + randSeq(5, 22), randSeq(5, 23) + seq.slice(40)));
  assert.ok(hits.every((h) => h.identity < 1));
});

test("one allergen contributes at most one window hit", () => {
  const motif = randSeq(80, 31);
  const subject = motif + randSeq(20, 32) + motif;
  assert.equal(scanWindows(motif, idx(subject)).length, 1);
});

test("random sequences do not clear the threshold", () => {
  const query = randSeq(250, 101);
  const db = [];
  for (let i = 0; i < 20; i++) db.push(randSeq(400, 200 + i));
  assert.deepEqual(scanWindows(query, idx(...db)), []);
});

// --------------------------------------------------------------- epitopes
test("exact 8-mer is found with correct positions", () => {
  const motif = "WYWYMKQH";
  const query = randSeq(30, 61) + motif + randSeq(30, 62);
  const subject = randSeq(12, 63) + motif + randSeq(12, 64) + randSeq(20, 65);
  const hits = findEpitopeMatches(query, idx(subject), 8);
  assert.equal(hits.length, 1);
  assert.equal(hits[0].kmer, motif);
  assert.equal(hits[0].queryStart, 30);
  assert.equal(hits[0].subjectStart, 12);
});

test("epitope screen ignores unknown residues", () => {
  assert.deepEqual(findEpitopeMatches("X".repeat(8), idx("X".repeat(40)), 8), []);
});

test("six-mer screen is looser than eight-mer", () => {
  const motif = "MKQHWY";
  const query = randSeq(20, 71) + motif + randSeq(20, 72);
  const index = idx(randSeq(20, 73) + motif + randSeq(20, 74));
  assert.ok(findEpitopeMatches(query, index, 6).length > 0);
  assert.equal(findEpitopeMatches(query, index, 8).length, 0);
});

test("k-mer coding is exact, with no false positives from collisions", () => {
  // 20k random windows: anything the screen reports must really be identical.
  const db = [];
  for (let i = 0; i < 25; i++) db.push(randSeq(800, 900 + i));
  const index = idx(...db);
  const query = randSeq(400, 1234);
  for (const h of findEpitopeMatches(query, index, 8)) {
    assert.equal(h.allergen.sequence.slice(h.subjectStart, h.subjectStart + 8), h.kmer);
    assert.equal(query.slice(h.queryStart, h.queryStart + 8), h.kmer);
  }
});

test("chance expectation scales with k and with query length", () => {
  const index = idx(randSeq(5000, 81));
  assert.ok(chanceExpectation(index, 6, 300) > chanceExpectation(index, 8, 300));
  assert.ok(chanceExpectation(index, 6, 600) > chanceExpectation(index, 6, 100));
  assert.equal(chanceExpectation(index, 8, 4), 0);
});

test("collapse merges one shared region into one hit", () => {
  const shared = randSeq(20, 111);
  const query = randSeq(15, 112) + shared + randSeq(15, 113);
  const subject = randSeq(7, 114) + shared + randSeq(7, 115) + randSeq(20, 116);
  const raw = findEpitopeMatches(query, idx(subject), 8);
  assert.equal(raw.length, 13);
  const merged = collapseRuns(raw);
  assert.equal(merged.length, 1);
  assert.equal(merged[0].kmer, shared);
  assert.equal(merged[0].k, 20);
  assert.equal(merged[0].queryStart, 15);
  assert.equal(merged[0].subjectStart, 7);
});

test("collapse keeps separate regions apart", () => {
  const a = randSeq(10, 121);
  const b = randSeq(10, 122);
  const query = a + randSeq(30, 123) + b;
  const subject = a + randSeq(30, 124) + b;
  const merged = collapseRuns(findEpitopeMatches(query, idx(subject), 8));
  assert.equal(merged.length, 2);
  // A stretch may run a residue longer where the flanking random sequence
  // happens to agree, so assert containment rather than exact equality.
  assert.ok(merged.some((h) => h.kmer.includes(a)));
  assert.ok(merged.some((h) => h.kmer.includes(b)));
});

test("collapse on empty input", () => {
  assert.deepEqual(collapseRuns([]), []);
});

// ---------------------------------------------------------------- scoring
const REC = {
  accession: "Q6PSU2",
  entryName: "CONG7_ARAHY",
  proteinName: "Conglutin-7",
  allergenName: "Ara h 2",
  organism: "Arachis hypogaea",
  sequence: "M".repeat(200),
  source: "UniProt KW-0020 (reviewed)",
};

function makeResult(identity, epitopeLen) {
  const r = { query: { name: "q", sequence: "M".repeat(200) }, windowHits: [], epitopeHits: [], neighborHits: [], notes: [] };
  if (identity != null) {
    const seg = "A".repeat(WINDOW_SIZE);
    r.windowHits = [
      {
        allergen: REC,
        identity,
        identityPct: Math.round(identity * 1000) / 10,
        queryStart: 0,
        queryEnd: WINDOW_SIZE,
        subjectStart: 0,
        subjectEnd: WINDOW_SIZE,
        querySegment: seg,
        subjectSegment: seg,
        alignmentMarkup: "|".repeat(WINDOW_SIZE),
      },
    ];
  }
  if (epitopeLen != null) {
    r.epitopeHits = [{ allergen: REC, kmer: "M".repeat(epitopeLen), k: epitopeLen, queryStart: 0, subjectStart: 0 }];
  }
  return r;
}

test("no evidence is LOW and zero", () => {
  const b = fuse(makeResult());
  assert.equal(b.score, 0);
  assert.equal(b.band, "LOW");
});

test("clearing the regulatory threshold is never LOW", () => {
  for (const identity of [0.3501, 0.4, 0.5, 0.99]) {
    assert.notEqual(fuse(makeResult(identity)).band, "LOW");
  }
});

test("identical to a known allergen is HIGH", () => {
  const b = fuse(makeResult(1.0, 80));
  assert.ok(b.score >= 95);
  assert.equal(b.band, "HIGH");
});

test("score is monotone in identity", () => {
  const scores = [0.36, 0.45, 0.55, 0.65, 0.8, 1.0].map((i) => fuse(makeResult(i)).score);
  assert.deepEqual(scores, [...scores].sort((a, b) => a - b));
});

test("score is monotone in epitope length", () => {
  const scores = [6, 8, 12, 16, 20, 40].map((k) => fuse(makeResult(null, k)).score);
  assert.deepEqual(scores, [...scores].sort((a, b) => a - b));
});

test("epitope evidence alone cannot reach HIGH", () => {
  const b = fuse(makeResult(null, 40));
  assert.notEqual(b.band, "HIGH");
  assert.ok(b.score > BAND_LOW_MAX);
});

test("short exact match only stays LOW", () => {
  assert.equal(fuse(makeResult(null, 6)).band, "LOW");
});

test("corroboration raises the score", () => {
  assert.ok(fuse(makeResult(0.45, 16)).score > fuse(makeResult(0.45)).score);
});

test("score never leaves 0..100", () => {
  for (const identity of [0.36, 0.5, 1.0]) {
    for (const k of [null, 8, 40, 200]) {
      const b = fuse(makeResult(identity, k));
      assert.ok(b.score >= 0 && b.score <= 100);
    }
  }
});

test("band boundaries", () => {
  assert.equal(bandFor(0), "LOW");
  assert.equal(bandFor(BAND_LOW_MAX), "LOW");
  assert.equal(bandFor(BAND_LOW_MAX + 0.1), "MEDIUM");
  assert.equal(bandFor(BAND_MEDIUM_MAX), "MEDIUM");
  assert.equal(bandFor(BAND_MEDIUM_MAX + 0.1), "HIGH");
  assert.equal(bandFor(100), "HIGH");
});

test("missing embedding signal is excluded, not counted as zero", () => {
  const b = fuse(makeResult(0.8));
  const emb = b.components.find((c) => c.name === "embedding");
  assert.equal(emb.subscore, null);
  assert.match(emb.explanation, /excluded/);
  assert.equal(fuse(makeResult(1.0)).score, 100);
});

test("caveats always carry the not-a-diagnosis line", () => {
  for (const r of [makeResult(), makeResult(1.0)]) {
    const joined = fuse(r).caveats.join(" ");
    assert.match(joined, /not a clinical diagnosis/);
    assert.match(joined, /LOW score is not a safety claim/);
  }
});

test("every component explains itself", () => {
  const b = fuse(makeResult(0.62, 11));
  for (const c of b.components) assert.ok(c.explanation.endsWith("."));
  const ident = b.components.find((c) => c.name === "identity");
  assert.match(ident.explanation, /Ara h 2/);
  assert.match(ident.explanation, /Q6PSU2/);
  assert.match(ident.explanation, /62%|62\.0%/);
});

// ------------------------------------------------------------ end to end
test("self match scores HIGH end to end", () => {
  const seq = randSeq(200, 9);
  const { result } = screenSequence(seq, idx(seq));
  assert.equal(result.band, "HIGH");
});

test("unrelated sequence scores LOW end to end", () => {
  const db = [];
  for (let i = 0; i < 20; i++) db.push(randSeq(400, 300 + i));
  const { result } = screenSequence(randSeq(250, 777), idx(...db));
  assert.equal(result.band, "LOW");
});

test("short sequence is noted and still screened", () => {
  const { result } = screenSequence(randSeq(40, 55), idx(randSeq(200, 56)));
  assert.ok(result.notes.some((n) => n.includes("shorter than")));
});
