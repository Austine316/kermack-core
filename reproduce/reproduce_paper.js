// Reproduces the numbers, tables and checks reported in the paper.
//   node reproduce/reproduce_paper.js            (about 3 minutes)
// Writes everything to reproduce/results/.
"use strict";
const fs = require("fs"), path = require("path"), { spawnSync } = require("child_process");
const { runValidation } = require("./validation.js");

const OUT = path.join(__dirname, "results");
fs.mkdirSync(OUT, { recursive: true });
const write = (f, s) => { fs.writeFileSync(path.join(OUT, f), s); console.log("  wrote results/" + f); };
const pct = (x) => (100 * x).toFixed(2);
const median = (a) => { const s = [...a].sort((x, y) => x - y), m = s.length >> 1; return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; };

// 1. Mean-field validation across the library (Section "Validation", Table S1)
console.log("1. Mean-field validation of the model library (one run per model, seed 1)");
const rows = runValidation(1);
write("validation.csv", "model,kind,compartments,N,scale,shift,max_deviation_percent,location,note\n" +
  rows.map((r) => [r.id, r.kind, r.compartments, r.N, r.scale, r.shift.toFixed(3), pct(r.deviation), `"${r.where}"`, r.note].join(",")).join("\n") + "\n");
const tex = (s) => String(s).replace(/_/g, "\\_");
const num = (n) => n.toLocaleString("en-US").replace(/,/g, "{,}");
write("table_validation.tex", rows.map((r) =>
  `\\texttt{${tex(r.id.replace("template:", "template "))}} & ${num(r.N)} & ${+r.scale.toPrecision(3)} & $${r.shift.toFixed(2)}$ & ${pct(r.deviation)} & ${r.note} \\\\`).join("\n") + "\n");
const ok = rows.filter((r) => !r.note), devs = ok.map((r) => 100 * r.deviation);
const summary = {
  models: rows.length, library: rows.filter((r) => r.kind === "library").length, templates: rows.filter((r) => r.kind === "template").length,
  within_5_percent: rows.filter((r) => r.deviation < 0.05).length,
  explained_exceptions: rows.filter((r) => r.note).map((r) => ({ id: r.id, note: r.note, deviation_percent: +pct(r.deviation) })),
  deviation_percent_excluding_exceptions: { median: +median(devs).toFixed(2), min: +Math.min(...devs).toFixed(2), max: +Math.max(...devs).toFixed(2) },
  population_sizes: { min: Math.min(...rows.map((r) => r.N)), median: median(rows.map((r) => r.N)), max: Math.max(...rows.map((r) => r.N)) },
  scaled_models: rows.filter((r) => r.scale !== 1).map((r) => ({ id: r.id, scale: +r.scale.toPrecision(3) })),
};
console.log("  " + JSON.stringify(summary.deviation_percent_excluding_exceptions), `${summary.within_5_percent} of ${summary.models} within 5% of N`);

// 2. Networks, interventions, SBML import (the corresponding test files print the reported numbers)
console.log("2. Networks, interventions and SBML import");
for (const t of ["test_network.js", "test_ode_interventions.js", "test_sbml.js"]) {
  const r = spawnSync(process.execPath, [path.join(__dirname, "..", "tests", t)], { encoding: "utf8" });
  write(t.replace(/^test_|\.js$/g, "") + ".txt", r.stdout + (r.stderr || ""));
  if (r.status !== 0) { console.log("  " + t + " failed"); process.exitCode = 1; }
}

// 3. Generative model: offline evaluation stored with the trained model (Table 1)
console.log("3. Generative model evaluation (held-out regions)");
const G = JSON.parse(fs.readFileSync(path.join(__dirname, "..", "generative", "model", "covid19_jhu_ddpm.json"), "utf8"));
const E = G.offline_evaluation, labels = { level: "Mean level of $y$", range: "Range of $y$", peak_day: "Day of peak", growth_rate: "Mean growth rate", growth_sd: "SD of daily growth rate", acf7: "Lag-7 autocorrelation" };
write("table_generative.tex", Object.entries(labels).map(([k, l]) => `${l} & ${E.countries[k].ks_syn_vs_test.toFixed(3)} & ${E.countries[k].ks_train_vs_test.toFixed(3)} \\\\`).join("\n") + "\n");
summary.generative = {
  train_windows: G.n_train_windows, test_windows: G.n_test_windows,
  memorisation_median_nn_rmse: Object.fromEntries(Object.entries(E).map(([g, e]) => [g, { synthetic_to_train: +e.nn_rmse_syn_to_train_median.toFixed(3), heldout_to_train: +e.nn_rmse_test_to_train_median.toFixed(3) }])),
};
write("summary.json", JSON.stringify(summary, null, 2) + "\n");
console.log("done");
