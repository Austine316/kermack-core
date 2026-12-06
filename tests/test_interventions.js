const A = require("../index.js");
const SEIR = `beta = 0.3
sigma = 0.2
gamma = 0.1
N = S + E + I + R
dS/dt = -beta*S*I/N
dE/dt = beta*S*I/N - sigma*E
dI/dt = sigma*E - gamma*I
dR/dt = gamma*I`;
const SEIRV = SEIR + "\ndV/dt = 0";
const base = (text, iv, extra = {}) => Object.assign({ version: 2, model_text: text, population: { initial_size: 20000, capacity: 20000 }, initial: { S: 19980, I: 20 }, stopping: { t_max: 400, stop_when_no_infected: true }, output_interval: 1, seed: 1, interventions: iv }, extra);
function ens(text, iv, n = 20, extra) {
  const r = []; for (let s = 1; s <= n; s++) { const e = A.createEngine(Object.assign(base(text, iv, extra), { seed: s })); e.advance(Infinity, 1e12); r.push({ cum: e.cum, st: e.stats }); }
  const cums = r.map((x) => x.cum).sort((a, b) => a - b);
  return { median: cums[n >> 1], major: r.filter((x) => x.cum > 400).length / n, st: r[0].st };
}
const fmt = (o) => `median cum ${o.median}, P(major) ${o.major}`;
console.log("no intervention     ", fmt(ens(SEIR, {})));
console.log("isolation p=.5 d=2  ", fmt(ens(SEIR, { isolation: { enabled: true, detect_prob: 0.5, detect_delay: 2, effectiveness: 0.9 } })));
let o = ens(SEIR, { isolation: { enabled: true, detect_prob: 0.5, detect_delay: 2, effectiveness: 0.9 }, tracing: { enabled: true, forward: true, backward: false, prob: 0.8, delay: 1, recursive: false } });
console.log("+ forward tracing   ", fmt(o), JSON.stringify(o.st));
o = ens(SEIR, { isolation: { enabled: true, detect_prob: 0.5, detect_delay: 2, effectiveness: 0.9 }, tracing: { enabled: true, forward: true, backward: true, prob: 0.8, delay: 1, recursive: true } });
console.log("+ fwd+bwd recursive ", fmt(o), JSON.stringify(o.st));
o = ens(SEIR, { lockdown: { enabled: true, mode: "time", t_start: 30, t_end: 120, reduction: 0.6 } });
console.log("lockdown 30-120 60% ", fmt(o), "lockdown days", o.st.lockdownDays.toFixed(1));
o = ens(SEIR, { lockdown: { enabled: true, mode: "threshold", on_above: 300, off_below: 50, reduction: 0.7 } });
console.log("threshold lockdown  ", fmt(o), "lockdown days", o.st.lockdownDays.toFixed(1));
o = ens(SEIRV, { vaccination: { enabled: true, from: "S", to: "V", doses_per_day: 200, efficacy: 0.9, t_start: 0, target_susceptible_only: false } }, 20, { initial: { S: 19980, I: 20, V: 0 } });
console.log("vaccination 200/day ", fmt(o), "doses", o.st.doses, "vaccinated", o.st.vaccinated);
// ODE with lockdown vs stochastic mean
const sl = base(SEIR, { lockdown: { enabled: true, mode: "time", t_start: 30, t_end: 120, reduction: 0.6 } });
const ode = A.solveODE(sl, A.buildModel(SEIR));
console.log("ODE cum with lockdown", ode.inc.reduce((a, b) => a + b).toFixed(0), "entries into I", ode.ent.reduce((a, r) => a + r[2], 0).toFixed(0));
// observation layer
const e = A.createEngine(base(SEIR, {})); e.advance(150, 1e12);
const ob = e.observe({ event: "enter:I", p_report: 0.3, delay_mean: 5, delay_sd: 2, interval: 7, seed: 3 });
console.log("observe weekly: truth", ob.truth.slice(8, 14).join(","), "| observed", ob.observed.slice(8, 14).join(","), "| sum ratio", (ob.observed.reduce((a, b) => a + b) / ob.truth.reduce((a, b) => a + b)).toFixed(3), "last bins (truncation):", ob.truth.slice(-2).join(","), "/", ob.observed.slice(-2).join(","));
// reproducibility with interventions across chunking
const ivx = { isolation: { enabled: true, detect_prob: 0.5, detect_delay: 2, effectiveness: 0.9 }, tracing: { enabled: true, forward: true, backward: true, prob: 0.8, delay: 1, recursive: true }, lockdown: { enabled: true, mode: "threshold", on_above: 300, off_below: 50, reduction: 0.5 } };
const a = A.createEngine(base(SEIR, ivx)); a.advance(Infinity, 1e12);
const b = A.createEngine(base(SEIR, ivx)); for (let tt = 0.37; !b.done; tt += 0.37) b.advance(tt, 1e12);
console.log("chunk-reproducible with interventions:", a.seriesCSV() === b.seriesCSV(), a.cum, b.cum);
console.log(a.eventCSV().split("\n").filter((l) => /detected|traced|lockdown/.test(l)).slice(0, 4));
