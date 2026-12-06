const A = require("../index.js");
const SEIR = `beta = 0.3
sigma = 0.2
gamma = 0.1
N = S + E + I + R
dS/dt = -beta*S*I/N
dE/dt = beta*S*I/N - sigma*E
dI/dt = sigma*E - gamma*I
dR/dt = gamma*I`;
// delay pmf sanity: gamma(5, 2) mean of pmf ~ 5 - 0.5 + ... ; P(a,x) known value
console.log("gammaP(2, 3) =", A.gammaP(2, 3).toFixed(6), "(exact 0.800852)");
const pmf = A.delayPmf(5, 2, 40);
let m = 0;
pmf.forEach((p, k) => (m += p * (k + 0.5)));
console.log("delay pmf sums to", pmf.reduce((a, b) => a + b).toFixed(6), "mean ≈", m.toFixed(3));
// synthetic data: truth beta=0.3, p=0.3, weekly reports of symptom onset (entries into I) with gamma(5,2) delay
const sc = { version: 2, model_text: SEIR, population: { initial_size: 100000, capacity: 100000 }, initial: { S: 99980, I: 20 }, stopping: { t_max: 140, stop_when_no_infected: true }, output_interval: 1, seed: 5 };
const e = A.createEngine(sc);
e.advance(140, 1e12);
const ob = e.observe({ event: "enter:I", p_report: 0.3, delay_mean: 5, delay_sd: 2, interval: 7, seed: 9 });
console.log("observed weekly:", ob.observed.join(","));
const M = A.buildModel(SEIR);
const spec = {
    event: "enter:I",
    delay_mean: 5,
    delay_sd: 2,
    likelihood: "negbin",
    t: ob.t,
    y: ob.observed,
    unknowns: [{ name: "beta", kind: "param", lo: 0.05, hi: 2, init: 0.5 }, { name: "p_report", kind: "p_report", lo: 0.01, hi: 1, init: 0.6 }, { name: "nb_k", kind: "nb_k", lo: 0.5, hi: 1000, init: 20 }]
};
let it = A.fitMLE(sc, M, spec),
    r, t0 = Date.now();
while (!(r = it.next()).done);
const R = r.value;
console.log("MLE in", Date.now() - t0, "ms,", R.evals, "evals, AIC", R.aic.toFixed(1));
for (const x of R.estimates) console.log(`  ${x.name.padEnd(9)} ${x.value.toFixed(4)}  95% [${x.lo95 && x.lo95.toFixed(4)}, ${x.hi95 && x.hi95.toFixed(4)}]`);
// ABC (small) on the stochastic model
const rng = A.makeRng(11);
const draws = [];
t0 = Date.now();
const spec2 = Object.assign({}, spec, { unknowns: spec.unknowns.slice(0, 2), likelihood: "poisson" });
for (let i = 0; i < 150; i++) draws.push(A.abcDraw(sc, M, spec2, rng, i + 1));
const S = A.abcSummarise(draws, spec2, 0.1);
console.log("ABC 150 draws in", Date.now() - t0, "ms; accepted", S.accepted, "tol", S.tolerance.toFixed(2));
for (const x of S.estimates) console.log(`  ${x.name.padEnd(9)} ${x.value.toFixed(4)}  95% [${x.lo95.toFixed(4)}, ${x.hi95.toFixed(4)}]`);
// PRCC
const VEC = A.TEMPLATES.VECTOR.text;
const MV = A.buildModel(VEC);
const sv = { version: 2, model_text: VEC, population: { initial_size: 50000, capacity: 60000 }, initial: { S_h: 9990, E_h: 0, I_hS: 10, I_hA: 0, R_h: 0, S_m: 40000, E_m: 0, I_m: 0 }, stopping: { t_max: 365, stop_when_no_infected: true }, output_interval: 1, seed: 1 };
it = A.prccSteps(sv, MV, { n: 120, range: 0.3 });
t0 = Date.now();
while (!(r = it.next()).done);
console.log("PRCC n=120 in", Date.now() - t0, "ms; R0:", r.value.result.R0.map((x) => `${x.name} ${x.prcc.toFixed(2)}${x.p < 0.05 ? "*" : ""}`).join(", "));
// CSV with dates
const csv = "date,cases\n2024-01-07,3\n2024-01-14,10\n2024-01-21,25\n";
const P = A.parseCSV(csv);
console.log("CSV:", P.headers, JSON.stringify(A.seriesFromRows(P.rows, 0, 1)));