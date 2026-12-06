const { buildModel, computeR0, createEngine, solveODE } = require("../index.js");
const show = (title, text) => {
  const M = buildModel(text);
  console.log("\n==", title, "errors:", M.errors, "warnings:", M.warnings.length);
  for (const f of M.flows) console.log(`  ${f.from >= 0 ? M.compartments[f.from] : "∅"} -> ${f.to >= 0 ? M.compartments[f.to] : "∅"} : ${f.text}  [${f.kind}${f.infectors.length ? " by " + f.infectors.map(i => M.compartments[i]) : ""}${f.timeDependent ? ", t" : ""}]`);
  return M;
};
const SEIR = `beta = 0.3
sigma = 0.2
gamma = 0.1
N = S + E + I + R
dS/dt = -beta*S*I/N
dE/dt = beta*S*I/N - sigma*E
dI/dt = sigma*E - gamma*I
dR/dt = gamma*I`;
let M = show("SEIR", SEIR);
console.log("  R0", computeR0(M, Float64Array.from([99980, 0, 20, 0]), M.infectedDefault), "infectedDefault", M.infectedDefault.map(i => M.compartments[i]));
show("SEIRD branching + combined exit", `beta=0.4
sigma=0.25
gamma=0.1
p=0.02
mu=0.001
N=S+E+I+R
dS/dt = mu*N - beta*S*I/N - mu*S
dE/dt = beta*S*I/N - (sigma + mu)*E
dI/dt = sigma*E - gamma*I - mu*I
dR/dt = (1 - p)*gamma*I - mu*R
dD/dt = p*gamma*I`);
show("saturating + seasonal", `b0=0.3
eps=0.3
a=0.001
gamma=0.1
w=0.005
N=S+I+R
dS/dt = -b0*(1+eps*cos(2*pi*t/365))*S*I/(N*(1+a*I)) + w*R
dI/dt = b0*(1+eps*cos(2*pi*t/365))*S*I/(N*(1+a*I)) - gamma*I
dR/dt = gamma*I - w*R`);
show("error: rate not vanishing", `k=0.1
dS/dt = -k*I
dI/dt = k*I`);
show("error: unknown name", `dS/dt = -beta*S`);
show("flows syntax", `beta=0.3
gamma=0.1
mu=0.01
N=S+I+R
-> S : mu*N
S -> I : beta*S*I/N
I -> R : gamma*I
S -> : mu*S
I -> : mu*I
R -> : mu*R`);
// engine vs ODE and final size, 2-stage infectious (R0 should be beta*(1/g1... ) )
const sc = (text, init, extra = {}) => Object.assign({ version: 2, model_text: text, population: { initial_size: 100000, capacity: 100000 }, initial: init, stopping: { t_max: 400, stop_when_no_infected: true }, output_interval: 1, seed: 11 }, extra);
let s = sc(SEIR, { S: 99980, E: 0, I: 20, R: 0 });
let e = createEngine(s), t0 = Date.now(); e.advance(Infinity, 1e9);
let o = solveODE(s);
console.log("\nSEIR run", Date.now() - t0, "ms", e.events, "events; final R", e.counts[3] / 1e5, "ODE", (o.x.at(-1)[3] / 1e5).toFixed(4), e.reason);
// births/deaths with capacity
const BD = `beta=0.3
gamma=0.1
mu=0.01
N=S+I+R
dS/dt = mu*N - beta*S*I/N - mu*S
dI/dt = beta*S*I/N - gamma*I - mu*I
dR/dt = gamma*I - mu*R`;
s = sc(BD, { S: 99900, I: 100, R: 0 }, { population: { initial_size: 100000, capacity: 125000 }, stopping: { t_max: 300, stop_when_no_infected: true } });
e = createEngine(s); t0 = Date.now(); e.advance(Infinity, 1e9); o = solveODE(s);
const tot = e.counts.reduce((a, b) => a + b);
console.log("births/deaths", Date.now() - t0, "ms", e.events, "events, N(T)", tot, "I(T)", e.counts[1], "ODE I(T)", o.x.at(-1)[1].toFixed(0), e.reason);
console.log(e.eventCSV().split("\n").filter(l => /outside/.test(l)).slice(0, 2));
// seasonal reproducibility across chunking
const SEAS = `b0=0.25
eps=0.4
gamma=0.1
w=0.01
N=S+I+R
dS/dt = -b0*(1+eps*cos(2*pi*t/365))*S*I/N + w*R
dI/dt = b0*(1+eps*cos(2*pi*t/365))*S*I/N - gamma*I
dR/dt = gamma*I - w*R`;
s = sc(SEAS, { S: 9950, I: 50, R: 0 }, { population: { initial_size: 10000, capacity: 10000 }, stopping: { t_max: 400, stop_when_no_infected: true } });
const a = createEngine(s); t0 = Date.now(); a.advance(Infinity, 1e9);
const b = createEngine(s); for (let tt = 0.37; !b.done; tt += 0.37) b.advance(tt, 1e9);
console.log("seasonal", Date.now() - t0, "ms", a.counts.join(), b.counts.join(), a.seriesCSV() === b.seriesCSV(), a.reason);
o = solveODE(s);
const mean = (arr) => arr.reduce((x, y) => x + y) / arr.length;
let sims = []; for (let sd = 1; sd <= 20; sd++) { const z = createEngine({ ...s, seed: sd, population: { initial_size: 10000, capacity: 10000 } }); z.advance(200, 1e9); sims.push(z.counts[1]); }
console.log("seasonal I(200): sim mean", mean(sims).toFixed(0), "ODE", o.x[200][1].toFixed(0));
