// The ODE with interventions must agree with the mean of the agent simulation.
const A = require("../index.js");
const SEIR = `beta = 0.3
sigma = 0.2
gamma = 0.1
N = S + E + I + R
dS/dt = -beta*S*I/N
dE/dt = beta*S*I/N - sigma*E
dI/dt = sigma*E - gamma*I
dR/dt = gamma*I`;
const sc = (iv, seed) => ({ version: 2, model_text: SEIR, population: { initial_size: 20000, capacity: 20000 }, initial: { S: 19980, I: 20 }, stopping: { t_max: 600, stop_when_no_infected: true }, output_interval: 1, seed, interventions: iv });
const M = A.buildModel(SEIR);
const cases = {
  "no intervention": {},
  "isolation p=.5 d=2 e=.9": { isolation: { enabled: true, detect_prob: 0.5, detect_delay: 2, effectiveness: 0.9 } },
  "isolation instant detection": { isolation: { enabled: true, detect_prob: 0.5, detect_delay: 0, effectiveness: 0.9 } },
  "forward tracing q=.7 tau=1": { isolation: { enabled: true, detect_prob: 0.5, detect_delay: 2, effectiveness: 0.9 }, tracing: { enabled: true, forward: true, prob: 0.7, delay: 1 } },
  "lockdown threshold": { lockdown: { enabled: true, mode: "threshold", on_above: 300, off_below: 50, reduction: 0.7 } },
  "vaccination 200/day": { vaccination: { enabled: true, from: "S", to: "R", doses_per_day: 200, efficacy: 0.9, t_start: 0 } },
};
let fail = 0;
for (const [lab, iv] of Object.entries(cases)) {
  const c = []; for (let s = 1; s <= 30; s++) { const e = A.createEngine(sc(iv, s)); e.advance(Infinity, 1e12); if (e.cum > 400) c.push(e.cum); }
  const sim = c.reduce((a, b) => a + b, 0) / c.length, ode = A.solveODE(sc(iv, 1), M).inc.reduce((a, b) => a + b);
  // vaccination races the epidemic, so each run's final size depends on its random take-off time: wider tolerance
  const tol = iv.vaccination ? 0.05 : 0.02;
  const rel = Math.abs(sim - ode) / ode, ok = rel < tol;
  if (!ok) fail++;
  console.log(`${ok ? "ok  " : "FAIL"} ${lab.padEnd(30)} simulation ${sim.toFixed(0).padStart(6)}   ODE ${ode.toFixed(0).padStart(6)}   ${(100 * rel).toFixed(2)}%`);
}
process.exit(fail ? 1 : 0);
