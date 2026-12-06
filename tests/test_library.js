// Every library model must parse, derive flows, validate, solve and simulate.
const A = require("../index.js");
let bad = 0;
for (const L of A.LIBRARY) {
  const M = A.buildModel(L.text);
  if (M.errors.length) { console.log("ERR ", L.id, M.errors); bad++; continue; }
  const N = Object.values(L.init).reduce((a, b) => a + b, 0);
  const init = {}; M.compartments.forEach((c) => (init[c] = L.init[c] || 0));
  const varies = M.flows.some((f) => f.from < 0 || f.to < 0);
  const sc = { version: 2, model_text: L.text, population: { initial_size: N, capacity: varies ? Math.ceil(N * (L.cap || 1.25)) : N }, initial: init, stopping: { t_max: L.tmax, stop_when_no_infected: true }, output_interval: L.dt || 1, seed: 1 };
  const errs = A.validateScenario(sc, M);
  if (errs.length) { console.log("VAL ", L.id, errs); bad++; continue; }
  const x0 = Float64Array.from(M.compartments.map((c) => init[c]));
  const R0 = A.computeR0(M, x0, M.infectedDefault), Rs = A.computeR0(M, x0, M.infectedDefault, true);
  const t0 = Date.now(); const o = A.solveODE(sc, M); const odeMs = Date.now() - t0;
  const neg = o.x.some((r) => r.some((v) => v < -1e-6 * N));
  const cum = o.inc.reduce((a, b) => a + b, 0);
  const t1 = Date.now(); const e = A.createEngine(sc); e.advance(Infinity, 3e6); const simMs = Date.now() - t1;
  const feats = A.modelFeatures(M).map((f) => f.key).join(",");
  console.log(`${neg ? "NEG " : "ok  "}${L.id.padEnd(18)} C=${M.compartments.length} flows=${M.flows.length} R0=${R0 == null ? "-" : R0.toFixed(2)} R(0)=${Rs == null ? "-" : Rs.toFixed(2)} odeCum=${cum.toFixed(0)} sim cum=${e.cum} t=${e.t.toFixed(0)} (${odeMs}+${simMs} ms) [${feats}]`);
  if (neg) bad++;
}
process.exit(bad ? 1 : 0);
