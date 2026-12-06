// Multi-column data: columns are mapped to the model and S/E/I/R counts are fitted with incidence.
const api = require("../index.js");
const SEIR = `beta = 0.5\nsigma = 0.25\ngamma = 0.2\nN = S + E + I + R\ndS/dt = -beta*S*I/N\ndE/dt = beta*S*I/N - sigma*E\ndI/dt = sigma*E - gamma*I\ndR/dt = gamma*I`;
const M = api.buildModel(SEIR);
const headers = ["time", "S", "E", "I", "R", "population", "new_infections", "cumulative_infections"];
const roles = api.autoMapColumns(headers, M);
console.log(roles.map((r, i) => headers[i] + ":" + r.role + (r.use ? "*" : "")).join("  "));
let fail = 0; const ok = (c, m) => { console.log((c ? "ok   " : "FAIL ") + m); if (!c) fail++; };
ok(roles[0].role === "time" && roles[6].role === "incidence" && roles[3].role === "prev:I" && roles[3].use && !roles[1].use && roles[7].role === "ignore", "time, incidence, I selected; S, R recognised but off; cumulative ignored");
ok(api.autoMapColumns(["date", "Infected", "Deaths", "cases"], api.buildModel("beta=0.3\ngamma=0.1\np=0.02\nN=S+I+R\ndS/dt=-beta*S*I/N\ndI/dt=beta*S*I/N-gamma*I\ndR/dt=(1-p)*gamma*I\ndD/dt=p*gamma*I")).map((r) => r.role + (r.use ? "*" : "")).join(",") === "time*,prev:I*,prev:D*,incidence*", "synonyms: Infected -> I, Deaths -> D, cases -> incidence");
// synthetic data from one stochastic run, then fit beta from I prevalence + incidence
const sc = { version: 2, model_text: SEIR, population: { initial_size: 20000, capacity: 20000 }, initial: { S: 19950, I: 50 }, stopping: { t_max: 80, stop_when_no_infected: false }, output_interval: 1, seed: 4 };
const e = api.createEngine(sc); e.advance(Infinity, 1e12);
const csv = [headers.join(",")].concat(e.series.t.slice(1).map((t, k) => { const c = e.series.counts[k + 1]; return [t, ...c, 20000, e.series.inc[k + 1], 0].join(","); })).join("\n");
const P = api.parseCSV(csv), rs = api.autoMapColumns(P.headers, M), ser = api.seriesFromColumns(P.rows, rs, null);
ok(!ser.error && ser.y && ser.prev.length === 1 && ser.prev[0].comp === "I", "series built: incidence + I");
const spec = { event: "infection", delay_mean: 0, delay_sd: 0, likelihood: "negbin", t: ser.t, y: ser.y, prev: ser.prev, p_report: 1,
  unknowns: [{ name: "beta", kind: "param", lo: 0.1, hi: 2, init: 0.3 }, { name: "nb_k", kind: "nb_k", lo: 1, hi: 1000, init: 20 }] };
const it = api.fitMLE(sc, M, spec); let r; while (!(r = it.next()).done);
const b = r.value.estimates[0];
console.log(`beta = ${b.value.toFixed(3)} (${b.lo95 && b.lo95.toFixed(3)} - ${b.hi95 && b.hi95.toFixed(3)}), prev streams ${r.value.prev.length}`);
ok(Math.abs(b.value - 0.5) < 0.05 && r.value.prev[0].mu.length === ser.t.length, "beta recovered from incidence + prevalence");
// prevalence only
const spec2 = Object.assign({}, spec, { y: null });
const it2 = api.fitMLE(sc, M, spec2); let r2; while (!(r2 = it2.next()).done);
ok(Math.abs(r2.value.estimates[0].value - 0.5) < 0.06, `beta from I alone: ${r2.value.estimates[0].value.toFixed(3)}`);
if (fail) process.exit(1);
