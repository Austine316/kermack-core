// Write an SIR model as ODEs, simulate one stochastic run and compare it with the ODE.
const K = require("../index.js");

const text = `
beta = 0.3     # transmission rate per day
gamma = 0.1    # recovery rate per day
N = S + I + R
dS/dt = -beta*S*I/N
dI/dt =  beta*S*I/N - gamma*I
dR/dt =  gamma*I`;

const M = K.buildModel(text);
console.log("flows derived from the equations:");
for (const f of M.flows) console.log(`  ${f.from >= 0 ? M.compartments[f.from] : "(entry)"} -> ${f.to >= 0 ? M.compartments[f.to] : "(exit)"} at rate ${f.text}`);

const x0 = { S: 0.999, I: 0.001, R: 0 }; // fractions are fine
const sug = K.suggestPopulation(M, x0, { tmax: 160 });
console.log(`suggested population ${sug.N} (${sug.reasons.join("; ")})`);

const N = sug.N,
    I0 = K.minSeeds(N);
const sc = {
    version: 2,
    model_text: text,
    population: { initial_size: N, capacity: N },
    initial: { S: N - I0, I: I0, R: 0 },
    stopping: { t_max: 160, stop_when_no_infected: false },
    output_interval: 1,
    seed: 42,
    system_scale: K.isScaleFree(M, [0.999, 0.001, 0]) ? 1 : N / sug.Nref
};
console.log("R0 =", K.computeR0(M, Object.values(sc.initial), M.infectedDefault).toFixed(2));

const ode = K.solveODE(sc, M);
const run = K.createEngine(sc);
run.advance(Infinity, 1e13);
const shifted = K.shiftSeries(ode, K.takeoffShift(ode, run.series, M, N));
console.log("\n  day   I (run)   I (ODE, take-off aligned)");
for (let k = 0; k < run.series.t.length; k += 20) console.log(`  ${String(run.series.t[k]).padStart(3)}  ${String(run.series.counts[k][1]).padStart(8)}  ${shifted.x[k][1].toFixed(0).padStart(10)}`);