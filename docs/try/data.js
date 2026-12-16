/**
 * Loading the allergen reference set in the browser, with no install step.
 *
 * Two sources, tried in order:
 *
 *   1. A bundled copy committed to this site at data/allergens.tsv. This is
 *      the fast, reproducible path: one request to the same origin, no
 *      third-party dependency, and the exact reference set that the site was
 *      published with. `python scripts/build_web_db.py` generates it.
 *
 *   2. A live fetch from the UniProt REST API. This keeps the site working
 *      with nothing committed, and keeps it current, at the cost of a
 *      cross-origin request that depends on UniProt being reachable and
 *      sending permissive CORS headers.
 *
 * The `stream` endpoint is used rather than `search` because paging `search`
 * requires reading the `Link` response header, which a browser cannot see
 * cross-origin unless the server explicitly exposes it. `stream` returns the
 * whole set in one response.
 */

export const UNIPROT_QUERY = "(keyword:KW-0020) AND (reviewed:true)";
const UNIPROT_FIELDS = [
  "accession",
  "id",
  "protein_name",
  "organism_name",
  "cc_allergen",
  "length",
  "sequence",
].join(",");

export const UNIPROT_STREAM_URL =
  "https://rest.uniprot.org/uniprotkb/stream" +
  `?query=${encodeURIComponent(UNIPROT_QUERY)}` +
  `&fields=${UNIPROT_FIELDS}&format=tsv`;

const BUNDLED_URL = new URL("data/allergens.tsv", import.meta.url).href;

// WHO/IUIS allergen nomenclature, e.g. "Ara h 2", "Bet v 1", "Gal d 1.0101".
const IUIS = /\b([A-Z][a-z]{2})\s+([a-z]{1,2})\s+(\d+(?:\.\d+)?)\b/;

export function extractAllergenName(proteinName) {
  const m = IUIS.exec(proteinName || "");
  return m ? `${m[1]} ${m[2]} ${m[3]}` : "";
}

/** Parse the UniProt TSV into records, mirroring loader.parse_uniprot_tsv. */
export function parseUniprotTsv(text, source) {
  const lines = text.split(/\r?\n/);
  if (lines.length < 2) return [];

  const header = lines[0].split("\t");
  const col = (...names) => {
    for (const n of names) {
      const i = header.indexOf(n);
      if (i !== -1) return i;
    }
    return -1;
  };
  const iAcc = col("Entry");
  const iName = col("Entry Name");
  const iProt = col("Protein names");
  const iOrg = col("Organism");
  const iSeq = col("Sequence");
  if (iAcc === -1 || iSeq === -1) throw new Error("Unexpected TSV columns from UniProt.");

  const seen = new Set();
  const records = [];
  for (let i = 1; i < lines.length; i++) {
    if (!lines[i]) continue;
    const f = lines[i].split("\t");
    const sequence = (f[iSeq] || "").toUpperCase().replace(/[^A-Z]/g, "");
    if (sequence.length < 30) continue;
    const proteinName = (f[iProt] || "").trim();
    records.push({
      accession: (f[iAcc] || "").trim(),
      entryName: iName === -1 ? "" : (f[iName] || "").trim(),
      proteinName,
      allergenName: extractAllergenName(proteinName),
      organism: iOrg === -1 ? "" : (f[iOrg] || "").trim(),
      sequence,
      source,
    });
  }

  // Deduplicate by sequence, preferring the entry we can name.
  records.sort((a, b) => {
    const an = a.allergenName ? 0 : 1;
    const bn = b.allergenName ? 0 : 1;
    return an - bn || a.accession.localeCompare(b.accession);
  });
  const kept = [];
  for (const r of records) {
    if (seen.has(r.sequence)) continue;
    seen.add(r.sequence);
    kept.push(r);
  }
  return kept;
}

/**
 * Load the reference set. Returns {records, origin, note}.
 * `onStatus` is called with human-readable progress strings.
 */
export async function loadAllergenDatabase(onStatus = () => {}) {
  // 1. Bundled copy.
  try {
    onStatus("Loading the bundled allergen reference set…");
    const resp = await fetch(BUNDLED_URL, { cache: "force-cache" });
    if (resp.ok) {
      const text = await resp.text();
      const records = parseUniprotTsv(text, "UniProt KW-0020 (reviewed), bundled with this site");
      if (records.length) {
        return {
          records,
          origin: "bundled",
          note: "Bundled with this site — the exact reference set it was published with.",
        };
      }
    }
  } catch {
    /* fall through to the live fetch */
  }

  // 2. Live fetch from UniProt.
  onStatus("No bundled copy found. Fetching the allergen set from UniProt…");
  let resp;
  try {
    resp = await fetch(UNIPROT_STREAM_URL);
  } catch (err) {
    throw new Error(
      "Could not reach the UniProt API from your browser, and this site has no bundled " +
        "copy of the allergen database. This is usually a network block or a CORS " +
        "restriction. You can still run AllerCheck locally — see the repository README. " +
        `(${err.message})`
    );
  }
  if (!resp.ok) {
    throw new Error(`UniProt returned HTTP ${resp.status} for the allergen query.`);
  }

  const text = await resp.text();
  const records = parseUniprotTsv(text, "UniProt KW-0020 (reviewed), fetched live");
  if (!records.length) throw new Error("UniProt returned no usable allergen entries.");
  return {
    records,
    origin: "uniprot",
    note: "Fetched live from the UniProt REST API just now.",
  };
}

/**
 * Parse a reference set the visitor supplied themselves, so the page still
 * works when it has no bundled copy and cannot reach UniProt. Accepts either
 * the UniProt TSV that scripts/fetch_data.py caches, or a plain FASTA.
 */
export function parseUserDatabase(text, filename = "local file") {
  const trimmed = text.trimStart();
  if (trimmed.startsWith(">")) return parseAllergenFasta(text, filename);
  return parseUniprotTsv(text, `Loaded from ${filename}`);
}

/** Parse a FASTA reference set, keeping UniProt-style headers' accessions. */
export function parseAllergenFasta(text, filename) {
  const records = [];
  const seen = new Set();
  let header = null;
  let chunks = [];

  const flush = () => {
    if (header === null) return;
    const sequence = chunks.join("").toUpperCase().replace(/[^A-Z]/g, "");
    if (sequence.length < 30 || seen.has(sequence)) return;
    seen.add(sequence);
    // sp|Q6PSU2|CONG7_ARAHY Conglutin-7 OS=Arachis hypogaea
    const bar = header.split("|");
    const accession = bar.length >= 3 ? bar[1] : header.split(/\s+/)[0];
    const entryName = bar.length >= 3 ? bar[2].split(/\s+/)[0] : "";
    const desc = header.slice(header.indexOf(" ") + 1);
    const os = /OS=([^=]+?)(?:\s+[A-Z]{2}=|$)/.exec(desc);
    const proteinName = desc.replace(/\s+[A-Z]{2}=.*$/, "").trim();
    records.push({
      accession,
      entryName,
      proteinName,
      allergenName: extractAllergenName(proteinName),
      organism: os ? os[1].trim() : "",
      sequence,
      source: `Loaded from ${filename}`,
    });
  };

  for (const line of text.split(/\r?\n/)) {
    if (line.startsWith(">")) {
      flush();
      header = line.slice(1).trim();
      chunks = [];
    } else {
      chunks.push(line);
    }
  }
  flush();
  return records;
}

/** Fetch one sequence by accession, for the worked examples. */
export async function fetchExample(accession) {
  const local = new URL(`data/${accession}.fasta`, import.meta.url).href;
  try {
    const resp = await fetch(local, { cache: "force-cache" });
    if (resp.ok) return await resp.text();
  } catch {
    /* fall through */
  }
  const resp = await fetch(`https://rest.uniprot.org/uniprotkb/${accession}.fasta`);
  if (!resp.ok) throw new Error(`Could not fetch ${accession} (HTTP ${resp.status}).`);
  return await resp.text();
}

export const EXAMPLES = [
  {
    accession: "Q6PSU2",
    title: "Ara h 2 — major peanut allergen",
    role: "Positive control. Should come back HIGH, matching itself at 100%.",
  },
  {
    accession: "P04406",
    title: "Human GAPDH — housekeeping enzyme",
    role: "Negative control. Should come back LOW.",
  },
  {
    accession: "P02236",
    title: "Soy leghemoglobin C2",
    role: "The precision-fermentation heme protein used in plant-based meat.",
  },
  {
    accession: "P02754",
    title: "β-lactoglobulin / Bos d 5",
    role: "The animal-free whey protein made by precision fermentation — and a known allergen.",
  },
];
