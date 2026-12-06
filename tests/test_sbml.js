// SBML import: function definitions, local parameters, assignment rules, counter species, fraction scaling.
// Needs an XML parser in Node: @xmldom/xmldom (installed by npm install; the browser has DOMParser).
const api = require("../index.js");
const fs = require("fs"), path = require("path");
let DOMParser;
try { ({ DOMParser } = require("@xmldom/xmldom")); } catch { console.log("skip: install the optional XML parser with  npm install  to run the SBML tests"); process.exit(0); }
const r = api.sbmlToModel(fs.readFileSync(path.join(__dirname, "fixtures/sir_counter.xml"), "utf8"), { DOMParser });
console.log(r.text); console.log(r.initial, r.warnings);
const M = api.buildModel(r.text);
if (M.errors.length) throw new Error(M.errors.join("; "));
if (M.compartments.join(",") !== "S,I,R") throw new Error("compartments " + M.compartments);
if (Math.abs(r.initial.S - 0.999) > 1e-12 || Math.abs(r.initial.I - 0.001) > 1e-12 || Math.abs(r.refPop - 1) > 1e-9) throw new Error("raw initial values");
const R0 = api.computeR0(M, M.compartments.map((n) => r.initial[n]), M.infectedDefault);
if (Math.abs(R0 - 3) > 1e-3) throw new Error("R0 " + R0);
console.log("ok  SBML import: R0 =", R0.toFixed(3));
// a BioModels catalogue entry (metadata) is recognised and the SBML file named
{
  const meta = `<Model><name>Sarkar2020</name><files><main><main><name>Sarkar2020.xml</name></main></main></files><publicationId>BIOMD0000000977</publicationId></Model>`;
  let msg = ""; try { api.sbmlToModel(meta, { DOMParser }); } catch (e) { msg = e.message; }
  console.log(msg);
  if (!/BIOMD0000000977/.test(msg) || !/Sarkar2020\.xml/.test(msg)) { console.log("FAIL metadata message"); process.exit(1); }
  console.log("ok   BioModels metadata recognised");
}
// a BioModels metadata export gives a clear message with the download link
{
  let msg = ""; try { api.sbmlToModel(fs.readFileSync(path.join(__dirname, "fixtures/biomodels_metadata_BIOMD0000000977.xml"), "utf8"), { DOMParser }); } catch (e) { msg = e.message; }
  console.log(msg);
  if (!/BIOMD0000000977\?filename=Sarkar2020\.xml/.test(msg)) { console.log("FAIL metadata message"); process.exit(1); }
  console.log("ok   BioModels metadata file recognised");
}
// end to end: the fraction-unit import, sized and scaled as the simulator does, follows its ODE
{
  const sug = api.suggestPopulation(M, r.initial, { tmax: 100 });
  const N = sug.N, f = N / sug.Nref, sf = api.isScaleFree(M, M.compartments.map((c) => r.initial[c]));
  const init = {}; for (const c of M.compartments) init[c] = Math.round(r.initial[c] * f);
  init.I = Math.max(init.I, api.minSeeds(N)); init.S = N - init.I - init.R;
  const sc = { version: 2, model_text: r.text, population: { initial_size: N, capacity: N }, initial: init, stopping: { t_max: 100, stop_when_no_infected: false }, output_interval: 0.5, seed: 3, system_scale: sf ? 1 : f };
  const o = api.solveODE(sc, M), e = api.createEngine(sc); e.advance(Infinity, 1e13);
  const A = api.shiftSeries(o, api.takeoffShift(o, e.series, M, N));
  let dev = 0; for (let k = 0; k < Math.min(A.x.length, e.series.counts.length); k++) for (let c = 0; c < 3; c++) dev = Math.max(dev, Math.abs(A.x[k][c] - e.series.counts[k][c]) / N);
  console.log(`${dev < 0.03 ? "ok  " : "FAIL"} imported fraction model at N = ${N} (${sf ? "scale-free" : "scaled x" + f}): max deviation ${(100 * dev).toFixed(2)}% of N`);
  if (dev >= 0.03) process.exit(1);
}
