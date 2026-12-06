const fs = require("fs");
const A = require("../index.js");
const T = A.TEMPLATES;
for (const [k, t] of Object.entries(T)) {
  const M = A.buildModel(t.text);
  const F = A.modelFeatures(M);
  console.log(k.padEnd(13), M.errors.length ? "ERR " + M.errors : F.map((f) => f.key).join(", "));
}
const M = A.buildModel(T.VECTOR.text);
const groups = A.relatedLiterature(A.modelFeatures(M));
console.log("\nVECTOR literature:", groups.map((g) => `${g.title}(${g.items.length})`).join("; "));
console.log("query:", A.modelSearchQuery(M, A.modelFeatures(M)));
const sc = (text, init, tmax = 250) => ({ version: 2, model_text: text, population: { initial_size: Object.values(init).reduce((a, b) => a + b), capacity: Math.ceil(1.2 * Object.values(init).reduce((a, b) => a + b)) }, initial: init, stopping: { t_max: tmax, stop_when_no_infected: true }, output_interval: 1, seed: 1 });
const MA = A.buildModel(T.SEIR.text), MB = A.buildModel(T.SEIRD.text);
const sa = sc(T.SEIR.text, { S: 99980, I: 20 }), sb = sc(T.SEIRD.text, { S: 99980, I: 20 });
const a = A.odeSummary(sa, MA), b = A.odeSummary(sb, MB);
console.log("\nSEIR vs SEIRD R0", a.R0.toFixed(3), b.R0.toFixed(3), "peak", a.peak.toFixed(0), b.peak.toFixed(0), "cum", a.cum.toFixed(0), b.cum.toFixed(0));
console.log(JSON.stringify(A.structuralDiff(MA, MB)));
let it = A.sensitivitySteps(sa, MA), r; while (!(r = it.next()).done); 
console.log("SEIR elasticities:", r.value.rows.map((x) => `${x.name}: R0 ${x.R0.toFixed(3)} peak ${x.peak.toFixed(2)} cum ${x.cum.toFixed(3)}`).join(" | "));
const sv = sc(T.VECTOR.text, { S_h: 9990, I_hS: 10, S_m: 40000 }, 365);
it = A.sensitivitySteps(sv, M); while (!(r = it.next()).done);
console.log("VECTOR R0 elasticities:", r.value.rows.filter((x) => !x.zero).map((x) => `${x.name} ${x.R0.toFixed(3)}`).join(", "));
// code export: Python, R and LaTeX versions of the model must be produced without errors
const out = require("os").tmpdir(), pj = (f) => require("path").join(out, f);
fs.writeFileSync(pj("vec.py"), A.toPython(M, sv)); fs.writeFileSync(pj("vec.R"), A.toR(M, sv)); fs.writeFileSync(pj("vec.tex"), A.toLatex(M, sv));
fs.writeFileSync(pj("asym.py"), A.toPython(A.buildModel(T.ASYMP.text), sc(T.ASYMP.text, { S: 99980, Is: 20 })));
fs.writeFileSync(pj("seas.py"), A.toPython(A.buildModel(T.SEASONAL.text), sc(T.SEASONAL.text, { S: 99950, I: 50 }, 1460)));
