/**
 * Runs the screening engine off the main thread, so the page stays responsive
 * and can show progress while an 80-mer scan sweeps the whole reference set.
 */
import { buildIndex, screenSequence } from "./engine.js";

let index = null;

self.onmessage = (event) => {
  const msg = event.data;

  if (msg.type === "init") {
    index = buildIndex(msg.records);
    self.postMessage({
      type: "ready",
      nRecords: index.records.length,
      nResidues: index.nResidues,
    });
    return;
  }

  if (msg.type === "screen") {
    if (!index) {
      self.postMessage({ type: "error", message: "The reference set has not finished loading." });
      return;
    }
    try {
      const out = [];
      for (let i = 0; i < msg.queries.length; i++) {
        const q = msg.queries[i];
        const { result, breakdown } = screenSequence(q, index, {
          onProgress: (f) =>
            self.postMessage({
              type: "progress",
              fraction: (i + f) / msg.queries.length,
              name: q.name,
            }),
        });
        out.push({ result, breakdown });
      }
      self.postMessage({ type: "done", results: out });
    } catch (err) {
      self.postMessage({ type: "error", message: err.message, stack: err.stack });
    }
  }
};
