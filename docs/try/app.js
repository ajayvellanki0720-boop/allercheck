/** UI glue for the in-browser screen. All computation happens in worker.js. */
import { EXAMPLES, fetchExample, loadAllergenDatabase, parseUserDatabase } from "./data.js";
import { EPITOPE_K_STRICT, IDENTITY_THRESHOLD, WINDOW_SIZE, collapseRuns, parseFasta } from "./engine.js";

const $ = (id) => document.getElementById(id);
const seqEl = $("seq");
const runEl = $("run");
const statusEl = $("status");
const barEl = $("bar");
const barFill = barEl.querySelector("i");
const resultsEl = $("results");

let worker = null;
let dbReady = false;

const esc = (s) =>
  String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));

function setStatus(text, isError = false) {
  statusEl.innerHTML = isError ? `<span style="color:var(--high)">${esc(text)}</span>` : esc(text);
}

function showProgress(fraction) {
  barEl.classList.add("on");
  barFill.style.width = `${Math.round(fraction * 100)}%`;
}

function hideProgress() {
  barEl.classList.remove("on");
  barFill.style.width = "0";
}

// ------------------------------------------------------------ bootstrapping
function startWorker(records, note) {
  if (!worker) {
    worker = new Worker(new URL("worker.js", import.meta.url), { type: "module" });
    worker.onmessage = onWorkerMessage;
    worker.onerror = (e) => setStatus(`Worker error: ${e.message}`, true);
  }
  worker.postMessage({ type: "init", records });
  $("dbnote").textContent = note;
  $("dbfallback").style.display = "none";
}

async function boot() {
  try {
    const { records, note } = await loadAllergenDatabase(setStatus);
    startWorker(records, note);
  } catch (err) {
    // Nothing bundled and UniProt unreachable. Rather than dead-end, let the
    // visitor supply the reference set themselves; it is read in the page.
    setStatus(err.message, true);
    hideProgress();
    $("dbfallback").style.display = "block";
  }
}

function onWorkerMessage(event) {
  const msg = event.data;
  if (msg.type === "ready") {
    dbReady = true;
    runEl.disabled = seqEl.value.trim().length === 0;
    setStatus(
      `Ready. ${msg.nRecords.toLocaleString()} allergen sequences ` +
        `(${msg.nResidues.toLocaleString()} residues) loaded in your browser.`
    );
  } else if (msg.type === "progress") {
    showProgress(msg.fraction);
    setStatus(`Screening ${msg.name}… ${Math.round(msg.fraction * 100)}%`);
  } else if (msg.type === "done") {
    hideProgress();
    setStatus("Done.");
    renderAll(msg.results);
    runEl.disabled = false;
  } else if (msg.type === "error") {
    hideProgress();
    setStatus(msg.message, true);
    runEl.disabled = false;
  }
}

// --------------------------------------------------------------- rendering
function highlightSequence(result) {
  const seq = result.query.sequence;
  const win = new Uint8Array(seq.length);
  const epi = new Uint8Array(seq.length);

  for (const h of result.windowHits) {
    for (let i = h.queryStart; i < Math.min(h.queryEnd, seq.length); i++) win[i] = 1;
  }
  for (const h of collapseRuns(result.epitopeHits.filter((x) => x.k >= EPITOPE_K_STRICT))) {
    for (let i = h.queryStart; i < Math.min(h.queryStart + h.kmer.length, seq.length); i++) epi[i] = 1;
  }

  let out = "";
  for (let i = 0; i < seq.length; i++) {
    if (i % 60 === 0) {
      if (i) out += "\n";
      out += `<span class="gut">${String(i + 1).padStart(5)} </span>`;
    }
    const cls = `${win[i] ? "hl " : ""}${epi[i] ? "ul" : ""}`.trim();
    out += cls ? `<span class="${cls}">${seq[i]}</span>` : seq[i];
  }
  return `<div class="seqbox">${out}</div>`;
}

function renderAlignment(h) {
  const rows = [];
  for (let i = 0; i < h.querySegment.length; i += 60) {
    const q = h.querySegment.slice(i, i + 60);
    const m = h.alignmentMarkup.slice(i, i + 60);
    const s = h.subjectSegment.slice(i, i + 60);
    rows.push(
      `query   ${String(h.queryStart + i + 1).padStart(5)}  ${esc(q)}\n` +
        `              ${esc(m)}\n` +
        `${h.allergen.accession.slice(0, 8).padEnd(8)}${String(h.subjectStart + i + 1).padStart(5)}  ${esc(s)}`
    );
  }
  return `<pre class="aln">${rows.join("\n\n")}</pre>`;
}

function label(rec) {
  return rec.allergenName ? `${rec.allergenName} (${rec.organism})` : `${rec.proteinName} (${rec.organism})`;
}

function renderOne({ result, breakdown }) {
  const band = breakdown.band;
  let html = `<div class="result"><h2>${esc(result.query.name)}</h2>`;
  html += `<p class="key">${result.query.sequence.length.toLocaleString()} amino acids</p>`;

  html += `<div class="scorecard">
    <div class="gauge ${band}">
      <div class="n">${breakdown.score}</div><div class="o">out of 100</div>
      <div class="b">${band}</div>
    </div>
    <div class="breakdown"><strong>How the score was reached</strong><ul>`;
  for (const c of breakdown.components) {
    html +=
      c.subscore === null
        ? `<li class="off"><b>${c.name}</b> — not used. ${esc(c.explanation)}</li>`
        : `<li><b>${c.name}</b> (${Math.round(c.subscore)}/100, weight ${Math.round(
            c.weight * 100
          )}%) — ${esc(c.explanation)}</li>`;
  }
  html += `</ul></div></div>`;

  html += `<h3>Where the risk sits in the sequence</h3>
    <p class="key"><span class="hl">shaded</span> = inside an ${WINDOW_SIZE}-mer window over the
    identity threshold &nbsp; <span class="ul">underlined</span> = exact shared stretch of
    ${EPITOPE_K_STRICT}+ residues</p>`;
  html += highlightSequence(result);

  html += `<h3>Evidence: ${WINDOW_SIZE}-mer identity screen</h3>`;
  if (!result.windowHits.length) {
    html += `<p class="key">No ${WINDOW_SIZE}-residue window reached &gt;${Math.round(
      IDENTITY_THRESHOLD * 100
    )}% identity to any entry in the reference set.</p>`;
  }
  result.windowHits.forEach((h, i) => {
    html += `<details${i === 0 ? " open" : ""}>
      <summary>${h.identityPct}% — ${esc(label(h.allergen))} — query ${h.queryStart + 1}-${h.queryEnd}</summary>
      <div><p class="key">Source: ${esc(h.allergen.source)} ·
      <a href="https://www.uniprot.org/uniprotkb/${esc(h.allergen.accession)}" target="_blank" rel="noopener">${esc(
        h.allergen.accession
      )}</a> · ${esc(h.allergen.proteinName)}</p>${renderAlignment(h)}</div></details>`;
  });

  html += `<h3>Evidence: exact shared stretches</h3>`;
  const strict = collapseRuns(result.epitopeHits.filter((h) => h.k >= EPITOPE_K_STRICT));
  if (!strict.length) {
    html += `<p class="key">No exact match of ${EPITOPE_K_STRICT} or more contiguous residues.</p>`;
  } else {
    html += `<table><tr><th>Length</th><th>Sequence</th><th>Query position</th><th>Allergen</th></tr>`;
    for (const h of strict.slice(0, 20)) {
      const shown = h.kmer.length <= 46 ? h.kmer : `${h.kmer.slice(0, 43)}…`;
      html += `<tr><td>${h.kmer.length}</td><td class="mono">${esc(shown)}</td>
        <td>${h.queryStart + 1}-${h.queryStart + h.kmer.length}</td>
        <td>${esc(label(h.allergen))}</td></tr>`;
    }
    html += `</table>`;
  }

  html += `<h3>What this score does not mean</h3><ul class="caveats">`;
  for (const c of breakdown.caveats) html += `<li>${esc(c)}</li>`;
  html += `</ul></div>`;
  return html;
}

function renderAll(results) {
  resultsEl.innerHTML = results.map(renderOne).join("");
  resultsEl.scrollIntoView({ behavior: "smooth", block: "start" });
}

// ------------------------------------------------------------------ events
function run() {
  const queries = parseFasta(seqEl.value);
  if (!queries.length) {
    setStatus("No sequence found in that input.", true);
    return;
  }
  resultsEl.innerHTML = "";
  runEl.disabled = true;
  setStatus("Screening…");
  showProgress(0);
  worker.postMessage({ type: "screen", queries });
}

runEl.addEventListener("click", run);
seqEl.addEventListener("input", () => {
  runEl.disabled = !dbReady || seqEl.value.trim().length === 0;
});
$("clear").addEventListener("click", () => {
  seqEl.value = "";
  resultsEl.innerHTML = "";
  runEl.disabled = true;
});
$("pick").addEventListener("click", () => $("file").click());
$("file").addEventListener("change", async (e) => {
  const f = e.target.files[0];
  if (!f) return;
  seqEl.value = await f.text();
  runEl.disabled = !dbReady;
  setStatus(`Loaded ${f.name}.`);
});

$("dbpick").addEventListener("click", () => $("dbfile").click());
$("dbfile").addEventListener("change", async (e) => {
  const f = e.target.files[0];
  if (!f) return;
  setStatus(`Reading ${f.name}\u2026`);
  try {
    const records = parseUserDatabase(await f.text(), f.name);
    if (!records.length) throw new Error("No usable sequences found in that file.");
    startWorker(records, `Loaded from ${f.name} in your browser.`);
  } catch (err) {
    setStatus(err.message, true);
  }
});

const exEl = $("examples");
for (const ex of EXAMPLES) {
  const b = document.createElement("button");
  b.className = "ex";
  b.innerHTML = `<b>${esc(ex.title)}</b><span>${esc(ex.role)}</span>`;
  b.addEventListener("click", async () => {
    setStatus(`Fetching ${ex.accession}…`);
    try {
      seqEl.value = await fetchExample(ex.accession);
      runEl.disabled = !dbReady;
      setStatus(`Loaded ${ex.accession}. Press "Screen sequence".`);
      if (dbReady) run();
    } catch (err) {
      setStatus(err.message, true);
    }
  });
  exEl.appendChild(b);
}

boot();
