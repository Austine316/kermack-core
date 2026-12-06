// Mean-field validation used in the paper (Section "Validation", Table S1).
//
// For every library model and template: choose the population size with suggestPopulation,
// rescale the initial values (with at least minSeeds(N) initially infected), apply system-size
// scaling where the rates are not homogeneous of degree one, draw one stochastic run, align its
// take-off with the ODE, and record the largest deviation over time and compartments as a
// fraction of N.
"use strict";
const K = require("../index.js");

function modelSpecs() {
  const lib = K.LIBRARY.map((L) => ({ id: L.id, text: L.text, init: L.init, tmax: L.tmax, kind: "library" }));
  const tpl = Object.entries(K.TEMPLATES).map(([k, T]) => ({ id: "template:" + k, text: T.text, init: T.init, tmax: T.tmax, kind: "template" }));
  return lib.concat(tpl);
}

function validateModel(spec, seed = 1) {
  const M = K.buildModel(spec.text);
  if (M.errors.length) throw new Error(`${spec.id}: ${M.errors.join("; ")}`);
  const names = M.compartments;
  const full = Object.fromEntries(names.map((c) => [c, spec.init[c] || 0]));
  const sug = K.suggestPopulation(M, full, { tmax: spec.tmax });
  const N = sug.N, scaleFree = K.isScaleFree(M, names.map((c) => full[c]));
  const f = scaleFree ? 1 : N / sug.Nref;

  // initial counts at size N; every seeded infected compartment gets its share of minSeeds(N)
  const infected = new Set(M.infectedDefault.map((i) => names[i]));
  const nSeeded = names.filter((c) => infected.has(c) && full[c] > 0).length || 1;
  const init = {}; let sum = 0, largest = names[0];
  for (const c of names) {
    const v = full[c]; let n = Math.round((v * N) / sug.Nref);
    if (v > 0 && n < 1) n = 1;
    if (v > 0 && infected.has(c)) n = Math.max(n, Math.ceil(K.minSeeds(N) / nSeeded));
    init[c] = n; sum += n; if (n > init[largest]) largest = c;
  }
  init[largest] += N - sum;

  const open = M.flows.some((fl) => fl.from < 0 || fl.to < 0);
  const sc = { version: 2, model_text: spec.text, population: { initial_size: N, capacity: open ? Math.ceil(N * 2.5) : N }, initial: init,
    stopping: { t_max: spec.tmax, stop_when_no_infected: false }, output_interval: spec.tmax / 200, seed, system_scale: f };
  const t0 = Date.now();
  const ode = K.solveODE(sc, M);
  const run = K.createEngine(sc); run.advance(Infinity, 1e13);
  const shift = K.takeoffShift(ode, run.series, M, N);
  const ref = K.shiftSeries(ode, shift);

  let dev = 0, where = "";
  const n = Math.min(ref.x.length, run.series.counts.length);
  for (let k = 0; k < n; k++) {
    const a = ref.x[k], b = run.series.counts[k], tot = a.reduce((p, q) => p + q, 0) || N;
    for (let c = 0; c < a.length; c++) {
      const d = Math.abs(a[c] - b[c]) / tot;
      if (d > dev) { dev = d; where = `${names[c]} at t = ${(+run.series.t[k]).toFixed(1)}`; }
    }
  }
  // explained exceptions: the ODE falls below ~50 infected in its troughs (fade-out), or a second
  // patch is seeded by importation (a second random delay that one global shift cannot remove)
  const note = sug.fadeout ? "fade-out" : /patches/.test(spec.id) ? "importation" : "";
  return { id: spec.id, kind: spec.kind, compartments: names.length, N, scale: f, shift, deviation: dev, where, note,
    reasons: sug.reasons, troughCount: sug.troughCount, ms: Date.now() - t0 };
}

function runValidation(seed = 1) { return modelSpecs().map((s) => validateModel(s, seed)); }

module.exports = { modelSpecs, validateModel, runValidation };
