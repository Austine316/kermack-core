// Contact networks: generator statistics, and SIR on a network vs known results.
const api = require("../index.js");
const SIR = `beta = 0.6\ngamma = 0.2\nN = S + I + R\ndS/dt = -beta*S*I/N\ndI/dt = beta*S*I/N - gamma*I\ndR/dt = gamma*I`;
const base = (contact, extra) => Object.assign({ version: 2, model_text: SIR, population: { initial_size: 5000, capacity: 5000 }, initial: { S: 4990, I: 10 },
  stopping: { t_max: 300, stop_when_no_infected: true }, output_interval: 1, seed: 3, contact }, extra || {});
let fail = 0; const check = (ok, msg) => { console.log((ok ? "ok   " : "FAIL ") + msg); if (!ok) fail++; };
for (const [type, deg] of [["random", { dist: "poisson", mean: 6 }], ["random", { dist: "negbin", mean: 6, r: 0.5 }], ["random", { dist: "fixed", mean: 6 }], ["lattice", {}], ["smallworld", { mean: 6 }], ["spatial", { dist: "poisson", mean: 6 }], ["scalefree", { mean: 6 }], ["tree", { dist: "poisson", mean: 2 }]]) {
  const G = api.buildNetwork(5000, { type, degree: deg, neighbourhood: 4, rewire: 0.1 }, 11), S = api.networkStats(G, 11);
  console.log(`${type.padEnd(10)} ${(deg.dist || "").padEnd(8)} <k>=${S.mean.toFixed(2)} var=${S.var.toFixed(2)} kmax=${S.kmax} C=${S.clustering.toFixed(3)} giant=${S.giant}`);
  if (type === "random" && deg.dist === "poisson") check(Math.abs(S.mean - 6) < 0.2 && Math.abs(S.var - 6) < 0.8, "Poisson configuration model: mean and variance near 6");
  if (type === "random" && deg.dist === "negbin") check(S.var > 3 * S.mean, "negative binomial: overdispersed");
  if (type === "lattice") check(Math.abs(S.mean - 4) < 0.1 && S.clustering === 0, "von Neumann lattice: degree 4, no triangles");
  if (type === "smallworld") check(S.clustering > 0.3, "small world keeps high clustering");
  if (type === "tree") check(S.edges === 4999 || S.components > 1, "tree has n-1 edges (or is a forest)");
}
// final size: SIR on a Poisson network vs the edge-based (Miller-Volz) final-size relation
// transmissibility T = tau/(tau+gamma), tau = beta/<k>; PGF g(x) = exp(<k>(x-1)), g'(x)/<k> = g(x)
// theta = 1 - T + T*g(theta)/... => theta = 1 - T + T*exp(<k>(theta-1)); final size = 1 - g(theta)
{
  const runs = 30, sizes = [];
  for (let r = 1; r <= runs; r++) { const e = api.makeEngine(base({ type: "random", degree: { dist: "poisson", mean: 6 } }, { seed: r })); e.advance(Infinity, 1e9); sizes.push(e.cum + 10); }
  const big = sizes.filter((s) => s > 250), mean = big.reduce((a, b) => a + b, 0) / big.length / 5000;
  const tau = 0.6 / 6, T = tau / (tau + 0.2); let th = 0.5; for (let i = 0; i < 500; i++) th = 1 - T + T * Math.exp(6 * (th - 1));
  const fs = 1 - Math.exp(6 * (th - 1));
  check(Math.abs(mean - fs) < 0.03, `final size on Poisson network ${mean.toFixed(3)} vs edge-based theory ${fs.toFixed(3)} (homogeneous ODE would give 0.94)`);
}
// interventions and agent info run
{
  const e = api.makeEngine(base({ type: "spatial", degree: { dist: "poisson", mean: 6 }, seed_cluster: true }, { interventions: { isolation: { enabled: true, detect_prob: 0.6, detect_delay: 1, effectiveness: 1 }, tracing: { enabled: true, forward: true, prob: 0.8, delay: 1 }, lockdown: { enabled: true, mode: "time", t_start: 20, t_end: 60, reduction: 0.5 }, vaccination: { enabled: true, from: "S", to: "R", doses_per_day: 20, efficacy: 0.9, t_start: 0 } } }));
  e.advance(Infinity, 1e9);
  const st = e.stats, info = e.agentInfo(0), eg = e.ego(0);
  check(st.detected > 0 && st.tracedFound > 0 && st.vaccinated > 0, `interventions on network: detected ${st.detected}, traced ${st.tracedFound}, vaccinated ${st.vaccinated}`);
  check(info.degree === eg.n1.length || eg.n1.length === 60, "agent info and ego network agree");
  check(e.netInfo.tau[0].rates[0].tau > 0.09 && e.netInfo.tau[0].rates[0].tau < 0.11, `per-contact rate tau = ${e.netInfo.tau[0].rates[0].tau.toFixed(4)} (beta/<k> = ${(0.6 / e.netInfo.mean).toFixed(4)})`);
}
// directed tree: infection only flows downstream
{
  const e = api.makeEngine(base({ type: "tree", degree: { dist: "fixed", mean: 2 }, downstream_only: true }, { initial: { S: 4999, I: 1 } }));
  e.advance(Infinity, 1e9);
  let bad = 0; const G = e.network; for (let a = 0; a < 5000; a++) { const i = e.agentInfo(a); if (i.infector >= 0 && G.parent[a] !== i.infector) bad++; }
  check(bad === 0, "downstream-only tree: every infector is the parent");
}
// births are rejected
{ let msg = ""; try { api.makeEngine(base({ type: "random", degree: { dist: "poisson", mean: 4 } }, { model_text: "mu=0.01\nbeta=0.3\ngamma=0.1\nN=S+I+R\ndS/dt=mu*N-beta*S*I/N-mu*S\ndI/dt=beta*S*I/N-gamma*I-mu*I\ndR/dt=gamma*I-mu*R" })); } catch (e) { msg = e.message; } check(/closed population/.test(msg), "network refuses births and deaths"); }
// network ODEs vs the mean of runs that took off, on the same network
{
  const SEIRt = `beta = 0.6\nsigma = 0.25\ngamma = 0.2\nN = S + E + I + R\ndS/dt = -beta*S*I/N\ndE/dt = beta*S*I/N - sigma*E\ndI/dt = sigma*E - gamma*I\ndR/dt = gamma*I`;
  for (const [type, deg, tolPeak, tolFinal] of [["random", { dist: "poisson", mean: 6 }, 0.04, 0.02], ["random", { dist: "negbin", mean: 6, r: 2 }, 0.04, 0.02], ["scalefree", { mean: 6 }, 0.08, 0.06]]) {
    const sc = base({ type, degree: deg }, { model_text: SEIRt, initial: { S: 4950, I: 50 }, stopping: { t_max: 200, stop_when_no_infected: false } });
    const M = api.buildModel(SEIRt), e0 = api.makeEngine(sc), o = api.solveEBCM(sc, M, e0.netInfo), I = 2, R = 3;
    let n = 0; const mean = new Float64Array(201); let fin = 0;
    for (let r = 1; r <= 12; r++) { const e = api.makeEngine(Object.assign({}, sc, { seed: r, contact: Object.assign({}, sc.contact, { network_seed: 3 }) })); e.advance(200, 1e12); const s2 = e.series; if (e.cum < 250) continue; n++; for (let k = 0; k <= 200; k++) mean[k] += s2.counts[Math.min(k, s2.counts.length - 1)][I]; fin += s2.counts[s2.counts.length - 1][R]; }
    const pk = (a) => a.reduce((b, v, k) => (v > b[0] ? [v, k] : b), [0, 0]);
    const [pm] = pk(Array.from(mean, (v) => v / n)), [om] = pk(o.x.map((r) => r[I])), fs = fin / n, fo = o.x[200][R];
    check(Math.abs(om - pm) / pm < tolPeak && Math.abs(fo - fs) / fs < tolFinal, `${type} ${deg.dist || ""}: edge-based ODE peak ${om.toFixed(0)} vs simulation ${pm.toFixed(0)}, final ${fo.toFixed(0)} vs ${fs.toFixed(0)}`);
  }
}
if (fail) { console.log(fail + " failures"); process.exit(1); }
