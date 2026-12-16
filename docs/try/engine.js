/**
 * AllerCheck screening engine — browser port.
 *
 * This is a faithful port of the Python package in allercheck/: same 80-mer
 * identity rule, same exact k-mer screen, same fusion arithmetic and the same
 * constants. tests/test_engine.mjs re-runs the Python test suite's assertions
 * against this file so the two implementations cannot drift apart silently.
 *
 * Everything here is pure: no DOM, no fetch, no globals. The worker and the
 * Node tests both import it unchanged.
 */

// ---------------------------------------------------------------- constants
export const STANDARD_AA = "ACDEFGHIKLMNPQRSTVWY";
export const WINDOW_SIZE = 80;
export const IDENTITY_THRESHOLD = 0.35;
export const EPITOPE_K_STRICT = 8;
export const EPITOPE_K_LOOSE = 6;
export const MIN_DB_SEQ_LEN = 30;

export const BAND_LOW_MAX = 33.0;
export const BAND_MEDIUM_MAX = 66.0;

export const CORROBORATION = 0.5;
export const IDENTITY_FLOOR = 45.0;
export const IDENTITY_SATURATION = 0.70;
export const EPITOPE_STRICT_FLOOR = 40.0;
export const EPITOPE_SATURATION = 20;
export const EPITOPE_LOOSE_ONLY = 15.0;
export const WEIGHTS = { identity: 0.5, epitope: 0.2, embedding: 0.3 };

// code 0 = unknown residue (X); 1..20 = the standard amino acids.
const UNKNOWN = 0;
const ALPHABET = 21;
const CODE = new Uint8Array(128);
for (let i = 0; i < STANDARD_AA.length; i++) CODE[STANDARD_AA.charCodeAt(i)] = i + 1;

// ------------------------------------------------------------------ parsing
export function cleanSequence(seq) {
  // Whitespace is removed; every other non-standard character becomes X, so
  // residue positions stay faithful to the input. Matches loader.clean_sequence.
  let out = "";
  for (const ch of seq.toUpperCase()) {
    if (/\s/.test(ch)) continue;
    out += STANDARD_AA.includes(ch) ? ch : "X";
  }
  return out;
}

export function parseFasta(text) {
  text = text.trim();
  if (!text) return [];
  if (!text.startsWith(">")) return [{ name: "query", sequence: cleanSequence(text) }];

  const out = [];
  let name = null;
  let chunks = [];
  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith(">")) {
      if (name !== null) out.push({ name, sequence: cleanSequence(chunks.join("")) });
      name = line.slice(1).trim() || `seq${out.length + 1}`;
      chunks = [];
    } else {
      chunks.push(line);
    }
  }
  if (name !== null) out.push({ name, sequence: cleanSequence(chunks.join("")) });
  return out.filter((s) => s.sequence.length > 0);
}

export function encode(sequence) {
  const out = new Uint8Array(sequence.length);
  for (let i = 0; i < sequence.length; i++) {
    const c = sequence.charCodeAt(i);
    out[i] = c < 128 ? CODE[c] : UNKNOWN;
  }
  return out;
}

// -------------------------------------------------------------------- index
/**
 * Encode the allergen database once. `records` is an array of
 * {accession, entryName, proteinName, allergenName, organism, sequence, source}.
 */
export function buildIndex(records) {
  const kept = records.filter((r) => r.sequence && r.sequence.length >= MIN_DB_SEQ_LEN);
  const encoded = kept.map((r) => encode(r.sequence));
  return { records: kept, encoded, nResidues: encoded.reduce((a, e) => a + e.length, 0) };
}

// ------------------------------------------------- 80-mer identity screen
/** Round half away from zero, matching the Python side's rounding. */
export function roundHalfUp(value, digits = 0) {
  const f = Math.pow(10, digits);
  return Math.sign(value) * Math.round(Math.abs(value) * f + Number.EPSILON) / f;
}

function alignmentMarkup(a, b) {
  let out = "";
  for (let i = 0; i < a.length; i++) {
    out += a[i] === b[i] && STANDARD_AA.includes(a[i]) ? "|" : " ";
  }
  return out;
}

/**
 * Ungapped diagonal scan, exactly as the Python implementation does it.
 *
 * For each database entry and each alignment offset, a rolling window of
 * WINDOW_SIZE counts identities. A window must lie entirely inside both
 * sequences, and unknown residues never count as a match.
 *
 * onProgress, if given, is called with a 0..1 fraction.
 */
export function scanWindows(querySequence, index, opts = {}) {
  const {
    windowSize = WINDOW_SIZE,
    identityThreshold = IDENTITY_THRESHOLD,
    maxHits = 25,
    onProgress = null,
  } = opts;

  const q = encode(querySequence);
  const L = q.length;
  if (L < windowSize) return [];

  const minMatches = Math.floor(identityThreshold * windowSize) + 1;
  const hits = [];
  const reportEvery = Math.max(1, Math.floor(index.records.length / 50));

  for (let r = 0; r < index.records.length; r++) {
    const s = index.encoded[r];
    const m = s.length;
    if (m < windowSize) continue;

    let bestCount = 0;
    let bestQ = -1;
    let bestS = -1;

    // Diagonal k means: query position i aligns to subject position i + k.
    for (let k = -(L - windowSize); k <= m - windowSize; k++) {
      const iFrom = Math.max(0, -k);
      const iTo = Math.min(L, m - k); // exclusive
      if (iTo - iFrom < windowSize) continue;

      // Prime the first window on this diagonal.
      let count = 0;
      for (let i = iFrom; i < iFrom + windowSize; i++) {
        const a = q[i];
        if (a !== UNKNOWN && a === s[i + k]) count++;
      }
      if (count > bestCount) {
        bestCount = count;
        bestQ = iFrom;
        bestS = iFrom + k;
      }
      // Roll it along the diagonal.
      for (let i = iFrom + 1; i + windowSize <= iTo; i++) {
        const outA = q[i - 1];
        if (outA !== UNKNOWN && outA === s[i - 1 + k]) count--;
        const inIdx = i + windowSize - 1;
        const inA = q[inIdx];
        if (inA !== UNKNOWN && inA === s[inIdx + k]) count++;
        if (count > bestCount) {
          bestCount = count;
          bestQ = i;
          bestS = i + k;
        }
      }
    }

    if (bestCount >= minMatches) {
      const rec = index.records[r];
      const qSeg = querySequence.slice(bestQ, bestQ + windowSize);
      const sSeg = rec.sequence.slice(bestS, bestS + windowSize);
      hits.push({
        allergen: rec,
        identity: bestCount / windowSize,
        identityPct: roundHalfUp((bestCount / windowSize) * 100, 1),
        queryStart: bestQ,
        queryEnd: bestQ + windowSize,
        subjectStart: bestS,
        subjectEnd: bestS + windowSize,
        querySegment: qSeg,
        subjectSegment: sSeg,
        alignmentMarkup: alignmentMarkup(qSeg, sSeg),
      });
    }

    if (onProgress && r % reportEvery === 0) onProgress(r / index.records.length);
  }

  hits.sort((a, b) => b.identity - a.identity || a.allergen.accession.localeCompare(b.allergen.accession));
  return hits.slice(0, maxHits);
}

// ------------------------------------------------------- exact k-mer screen
/**
 * Exact shared k-mers.
 *
 * The query's k-mers are indexed (there are only a few hundred) and the
 * database is streamed past them with a rolling base-21 code. The code is an
 * exact injective encoding, not a hash: 21^8 is about 3.8e10, well inside the
 * 2^53 range where doubles represent integers exactly, so there are no
 * collisions to re-verify.
 */
export function findEpitopeMatches(querySequence, index, k = EPITOPE_K_STRICT, maxHits = 2000) {
  if (querySequence.length < k) return [];
  const q = encode(querySequence);

  let pow = 1;
  for (let i = 0; i < k - 1; i++) pow *= ALPHABET;

  // query code -> list of start positions
  const queryCodes = new Map();
  {
    let code = 0;
    let unknown = 0;
    for (let i = 0; i < q.length; i++) {
      if (i >= k) {
        code -= q[i - k] * pow;
        if (q[i - k] === UNKNOWN) unknown--;
      }
      code = code * ALPHABET + q[i];
      if (q[i] === UNKNOWN) unknown++;
      if (i >= k - 1 && unknown === 0) {
        const at = i - k + 1;
        const list = queryCodes.get(code);
        if (list) list.push(at);
        else queryCodes.set(code, [at]);
      }
    }
  }
  if (queryCodes.size === 0) return [];

  const hits = [];
  for (let r = 0; r < index.records.length; r++) {
    const s = index.encoded[r];
    let code = 0;
    let unknown = 0;
    for (let i = 0; i < s.length; i++) {
      if (i >= k) {
        code -= s[i - k] * pow;
        if (s[i - k] === UNKNOWN) unknown--;
      }
      code = code * ALPHABET + s[i];
      if (s[i] === UNKNOWN) unknown++;
      if (i >= k - 1 && unknown === 0) {
        const qPositions = queryCodes.get(code);
        if (qPositions !== undefined) {
          const sPos = i - k + 1;
          for (const qPos of qPositions) {
            hits.push({
              allergen: index.records[r],
              kmer: querySequence.slice(qPos, qPos + k),
              k,
              queryStart: qPos,
              subjectStart: sPos,
            });
            if (hits.length >= maxHits) return hits;
          }
        }
      }
    }
  }
  return hits;
}

/** Merge overlapping k-mer hits on the same diagonal into maximal stretches. */
export function collapseRuns(hits) {
  if (hits.length === 0) return [];
  const ordered = [...hits].sort(
    (a, b) =>
      a.allergen.accession.localeCompare(b.allergen.accession) ||
      (a.subjectStart - a.queryStart) - (b.subjectStart - b.queryStart) ||
      a.queryStart - b.queryStart
  );

  const merged = [];
  let current = ordered[0];
  let runEnd = current.queryStart + current.k;

  const finish = (start, end) => {
    const length = end - start.queryStart;
    if (length === start.k) return start;
    return {
      allergen: start.allergen,
      kmer: start.allergen.sequence.slice(start.subjectStart, start.subjectStart + length),
      k: length,
      queryStart: start.queryStart,
      subjectStart: start.subjectStart,
    };
  };

  for (let i = 1; i < ordered.length; i++) {
    const h = ordered[i];
    const sameDiagonal =
      h.allergen.accession === current.allergen.accession &&
      h.subjectStart - h.queryStart === current.subjectStart - current.queryStart;
    if (sameDiagonal && h.queryStart <= runEnd) {
      runEnd = Math.max(runEnd, h.queryStart + h.k);
      continue;
    }
    merged.push(finish(current, runEnd));
    current = h;
    runEnd = h.queryStart + h.k;
  }
  merged.push(finish(current, runEnd));

  merged.sort(
    (a, b) => b.k - a.k || a.allergen.accession.localeCompare(b.allergen.accession) || a.queryStart - b.queryStart
  );
  return merged;
}

export function chanceExpectation(index, k, queryLength) {
  const nQueryKmers = Math.max(0, queryLength - k + 1);
  return (nQueryKmers * index.nResidues) / Math.pow(20, k);
}

// ----------------------------------------------------------------- scoring
export function bandFor(score) {
  if (score <= BAND_LOW_MAX) return "LOW";
  if (score <= BAND_MEDIUM_MAX) return "MEDIUM";
  return "HIGH";
}

function allergenLabel(rec) {
  return rec.allergenName
    ? `${rec.allergenName} (${rec.organism})`
    : `${rec.proteinName} (${rec.organism})`;
}

function identityComponent(result) {
  const hits = result.windowHits;
  if (hits.length === 0) {
    return {
      name: "identity",
      subscore: 0,
      weight: WEIGHTS.identity,
      explanation: `No ${WINDOW_SIZE}-residue window reached >${Math.round(
        IDENTITY_THRESHOLD * 100
      )}% identity to any known allergen.`,
    };
  }
  const best = hits.reduce((a, b) => (b.identity > a.identity ? b : a));
  const span = IDENTITY_SATURATION - IDENTITY_THRESHOLD;
  const frac = Math.min(1, (best.identity - IDENTITY_THRESHOLD) / span);
  return {
    name: "identity",
    subscore: IDENTITY_FLOOR + (100 - IDENTITY_FLOOR) * frac,
    weight: WEIGHTS.identity,
    explanation:
      `${best.identityPct}% identity over ${WINDOW_SIZE} aa to ${allergenLabel(best.allergen)} ` +
      `(${best.allergen.accession}), query residues ${best.queryStart + 1}-${best.queryEnd}. ` +
      `This clears the Codex/EFSA >${Math.round(IDENTITY_THRESHOLD * 100)}% threshold.`,
  };
}

function epitopeComponent(result) {
  const strict = collapseRuns(result.epitopeHits.filter((h) => h.k >= EPITOPE_K_STRICT));
  const loose = collapseRuns(result.epitopeHits.filter((h) => h.k >= EPITOPE_K_LOOSE));

  if (strict.length) {
    const best = strict.reduce((a, b) => (b.kmer.length > a.kmer.length ? b : a));
    const length = best.kmer.length;
    const span = EPITOPE_SATURATION - EPITOPE_K_STRICT;
    const frac = span ? Math.min(1, (length - EPITOPE_K_STRICT) / span) : 1;
    return {
      name: "epitope",
      subscore: EPITOPE_STRICT_FLOOR + (100 - EPITOPE_STRICT_FLOOR) * frac,
      weight: WEIGHTS.epitope,
      explanation:
        `Exact ${length}-residue stretch shared with ${allergenLabel(best.allergen)} ` +
        `(${best.allergen.accession}) at query residues ${best.queryStart + 1}-${best.queryStart + length}.`,
    };
  }
  if (loose.length) {
    const best = loose.reduce((a, b) => (b.kmer.length > a.kmer.length ? b : a));
    return {
      name: "epitope",
      subscore: EPITOPE_LOOSE_ONLY,
      weight: WEIGHTS.epitope,
      explanation:
        `Only short exact matches: longest is ${best.kmer.length} residues with ` +
        `${allergenLabel(best.allergen)}. Matches this short arise by chance routinely, ` +
        `so this is close to no evidence on its own.`,
    };
  }
  return {
    name: "epitope",
    subscore: 0,
    weight: WEIGHTS.epitope,
    explanation: `No exact match of ${EPITOPE_K_LOOSE} or more contiguous residues.`,
  };
}

function embeddingComponent(result) {
  const hits = result.neighborHits || [];
  if (hits.length === 0) {
    return {
      name: "embedding",
      subscore: null,
      weight: WEIGHTS.embedding,
      explanation:
        "Protein-language-model similarity was not run, so this signal is excluded " +
        "and the other signals carry the full weight.",
    };
  }
  const best = hits[0];
  return {
    name: "embedding",
    subscore: Math.max(0, Math.min(100, best.subscore)),
    weight: WEIGHTS.embedding,
    explanation: best.explanation,
  };
}

export function fuse(result) {
  const components = [identityComponent(result), epitopeComponent(result), embeddingComponent(result)];
  const available = components.filter((c) => c.subscore !== null);

  if (available.length === 0) {
    return {
      score: 0,
      band: "LOW",
      components,
      caveats: ["No signal could be computed, so this is not a result. Check the input."],
    };
  }

  const maxWeight = Math.max(...Object.values(WEIGHTS));
  const weighted = available.map((c) => ({ name: c.name, value: c.subscore * (c.weight / maxWeight) }));
  const strongestEntry = weighted.reduce((a, b) => (b.value > a.value ? b : a));
  const strongest = Math.min(100, strongestEntry.value);
  const others = weighted.filter((w) => w.name !== strongestEntry.name).map((w) => w.value);
  const lift = others.length
    ? (1 - strongest / 100) * CORROBORATION * (others.reduce((a, b) => a + b, 0) / others.length)
    : 0;
  const score = roundHalfUp(Math.min(100, strongest + lift), 1);

  const caveats = [
    "This is a screening flag, not a clinical diagnosis, and not a regulatory determination. " +
      "A high score means 'this resembles a known allergen enough to warrant testing', not 'this is an allergen'.",
    "A LOW score is not a safety claim. Novel proteins with no homolog in the reference set score " +
      "LOW by construction, which is exactly the blind spot this tool cannot see past.",
    "The reference set is the UniProt allergen-keyword subset. Anything absent from it cannot be " +
      "matched, and curated regulatory databases (AllergenOnline, COMPARE) contain entries this one does not.",
  ];
  if (components.some((c) => c.name === "embedding" && c.subscore === null)) {
    caveats.push("The embedding signal was unavailable for this run.");
  }
  for (const n of result.notes || []) caveats.push(n);

  return { score, band: bandFor(score), components, caveats };
}

// ---------------------------------------------------------------- pipeline
export function screenSequence(sequence, index, opts = {}) {
  const { name = "query", onProgress = null } = opts;
  const clean = cleanSequence(typeof sequence === "string" ? sequence : sequence.sequence);
  const queryName = typeof sequence === "string" ? name : sequence.name;

  const result = {
    query: { name: queryName, sequence: clean },
    windowHits: [],
    epitopeHits: [],
    neighborHits: [],
    notes: [],
  };

  if (clean.length < WINDOW_SIZE) {
    result.notes.push(
      `Sequence is ${clean.length} aa, shorter than the ${WINDOW_SIZE} aa regulatory window, ` +
        `so the identity screen was skipped. Epitope matching still ran.`
    );
  }

  const t0 = Date.now();
  result.windowHits = scanWindows(clean, index, { onProgress });
  const strict = findEpitopeMatches(clean, index, EPITOPE_K_STRICT);
  const loose = findEpitopeMatches(clean, index, EPITOPE_K_LOOSE);
  result.epitopeHits = strict.concat(loose);
  const elapsed = (Date.now() - t0) / 1000;

  if (loose.length) {
    const expected = chanceExpectation(index, EPITOPE_K_LOOSE, clean.length);
    result.notes.push(
      `${loose.length} exact 6-mer match(es). Roughly ${expected.toFixed(1)} would be expected by ` +
        `chance against a database this size, so 6-mer hits alone are weak evidence.`
    );
  }
  result.notes.push(
    `Rule-based screen took ${elapsed.toFixed(2)}s in your browser against ` +
      `${index.records.length.toLocaleString()} allergen sequences.`
  );

  const breakdown = fuse(result);
  result.score = breakdown.score;
  result.band = breakdown.band;
  return { result, breakdown };
}
