// ---------------------------------------------------------------------------
// Simulation engine: individual-based, event-driven (Gillespie direct method)
// simulation of any model written in the model language (model.js) under
// homogeneous mixing, with interventions (lockdown, vaccination, testing and
// isolation, forward/backward contact tracing) and an observation layer.
// Runs in a Web Worker in the page and in Node.
// ---------------------------------------------------------------------------

function makeRng(seed) {
  // splitmix32 to seed sfc32 (period ~2^128)
  let s = seed >>> 0;
  const sm = () => { s = (s + 0x9e3779b9) >>> 0; let z = s; z = Math.imul(z ^ (z >>> 16), 0x85ebca6b); z = Math.imul(z ^ (z >>> 13), 0xc2b2ae35); return (z ^ (z >>> 16)) >>> 0; };
  let a = sm(), b = sm(), c = sm(), d = sm();
  return function () {
    a >>>= 0; b >>>= 0; c >>>= 0; d >>>= 0;
    let t = (a + b) | 0; a = b ^ (b >>> 9); b = (c + (c << 3)) | 0; c = (c << 21) | (c >>> 11); d = (d + 1) | 0; t = (t + d) | 0; c = (c + t) | 0;
    return (t >>> 0) / 4294967296;
  };
}
function gaussian(rng) { let u = 0; while (u === 0) u = rng(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * rng()); }
// Gamma(shape k, scale th) by Marsaglia-Tsang
function sampleGamma(rng, k, th) {
  if (k < 1) return sampleGamma(rng, k + 1, th) * Math.pow(rng(), 1 / k);
  const d = k - 1 / 3, c = 1 / Math.sqrt(9 * d);
  for (;;) {
    let x, v;
    do { x = gaussian(rng); v = 1 + c * x; } while (v <= 0);
    v = v * v * v; const u = rng();
    if (u < 1 - 0.0331 * x * x * x * x || Math.log(u) < 0.5 * x * x + d * (1 - v + Math.log(v))) return d * v * th;
  }
}
// delay with given mean and sd (gamma; sd = 0 means a fixed delay)
function sampleDelay(rng, mean, sd) {
  if (!(mean > 0)) return 0;
  if (!(sd > 0)) return mean;
  const k = (mean / sd) ** 2, th = (sd * sd) / mean;
  return sampleGamma(rng, k, th);
}

const OUTSIDE = 254, EMPTY = 255, ISO_FLAG = 128;
const TIME_STEP = 0.01; // rates that depend on t are held constant on this grid
// codes in the event log's "by" column
const BY = { TRANSITION: -1, SEED: -2, VACCINATION: -3, INFECTION_UNKNOWN: -4, DETECTED: -10, TRACED: -11, LOCK_ON: -12, LOCK_OFF: -13 };

// Scenario (version 2):
// { version, model_text, population: { initial_size, capacity }, initial: {X: n},
//   stopping: { t_max, stop_when_no_infected, cumulative_infections }, stop_compartments: [names],
//   output_interval, seed, param_overrides: {name: value}, interventions: {...}, observation: {...} }
function validateScenario(sc, model) {
  const errs = [];
  model = model || buildModel(sc.model_text);
  if (model.errors.length) return model.errors.slice();
  const N = sc.population && sc.population.initial_size, cap = sc.population && sc.population.capacity;
  if (N === 0) errs.push("Set the initial conditions: every compartment is 0. Give each population (e.g. humans and mosquitoes) its susceptibles.");
  else if (!Number.isInteger(N) || N < 1 || N > 2000000) errs.push("Population size must be a whole number between 1 and 2,000,000.");
  if (!Number.isInteger(cap) || cap < N || cap > 2000000) errs.push("Capacity must be a whole number at least the population size (max 2,000,000).");
  let sum = 0;
  for (const c of model.compartments) {
    const v = (sc.initial || {})[c] || 0;
    if (!Number.isInteger(v) || v < 0) errs.push(`Initial ${c} must be a whole number ≥ 0.`);
    sum += v;
  }
  if (Number.isInteger(N) && sum !== N) errs.push(`Initial counts add up to ${sum.toLocaleString("en-US")}, but the population size is ${N.toLocaleString("en-US")}.`);
  for (const c of sc.stop_compartments || []) if (!model.compartments.includes(c)) errs.push(`Stop rule: "${c}" is not a compartment.`);
  const iv = sc.interventions || {};
  if (iv.vaccination && iv.vaccination.enabled) {
    const v = iv.vaccination;
    if (!model.compartments.includes(v.from) || !model.compartments.includes(v.to) || v.from === v.to) errs.push("Vaccination: choose two different compartments to move people from and to.");
    if (!(v.doses_per_day >= 0)) errs.push("Vaccination: doses per day must be ≥ 0.");
  }
  if (iv.lockdown && iv.lockdown.enabled && !(iv.lockdown.reduction >= 0 && iv.lockdown.reduction <= 1)) errs.push("Lockdown: contact reduction must be between 0 and 100%.");
  if (iv.tracing && iv.tracing.enabled && !(iv.isolation && iv.isolation.enabled)) errs.push("Contact tracing starts from detected cases: switch on testing and isolation too.");
  // every rate must be finite at t = 0 (an empty population in a denominator, e.g. Nm = 0, is not)
  if (N > 0) {
    const x0 = Float64Array.from(model.compartments.map((c) => (sc.initial || {})[c] || 0));
    const d0 = model._evalDerived(x0, 0);
    for (const f of model.flows) {
      if (f.from >= 0 && x0[f.from] === 0) continue;
      const r = f.fn(x0, model._p, d0, 0);
      if (!isFinite(r)) {
        const lbl = `${f.from >= 0 ? model.compartments[f.from] : "outside"} → ${f.to >= 0 ? model.compartments[f.to] : "outside"}`;
        errs.push(`At t = 0 the rate of ${lbl} (${f.text}) is not a finite number: a denominator is zero. Check that every population in the model has individuals at t = 0.`);
      }
    }
  }
  const st = sc.stopping || {};
  if (!(st.t_max > 0)) errs.push("Time limit must be greater than 0.");
  if (!(sc.output_interval > 0)) errs.push("Output interval must be greater than 0.");
  return errs;
}

// ---------------------------------------------------------------------------
// System-size scaling (Kurtz): simulate a model written for a reference population
// N_ref with N individuals, keeping its dynamics. With f = N / N_ref every rate becomes
//   r_f(y) = f * r(y / f),
// so the scaled ODE is exactly f times the original solution, and the individual-based
// process is the density-dependent family whose large-f limit is that ODE. Models whose
// rates are homogeneous of degree 1 (frequency dependence, per-capita rates) are
// unchanged by scaling; density dependence, constant recruitment and populations given as
// fractions (N_ref = 1) or in absolute numbers (millions) are handled correctly.
// ---------------------------------------------------------------------------
function withScale(M, f) {
  if (!(f > 0) || Math.abs(f - 1) < 1e-12 || M._scale === f) return M;
  const C = M.compartments.length, buf = new Float64Array(C), ev = M._evalDerived;
  const toRef = (x) => { for (let i = 0; i < C; i++) buf[i] = x[i] / f; return buf; };
  const M2 = Object.assign({}, M);
  M2._evalDerived = (x, t) => ev(toRef(x), t);
  M2.flows = M.flows.map((fl) => Object.assign({}, fl, { fn: (x, P, d, t) => f * fl.fn(toRef(x), P, d, t) }));
  M2._scale = f;
  return M2;
}
// true if every rate is homogeneous of degree 1 in the counts (then population size does not change the dynamics)
function isScaleFree(M, x0) {
  const C = M.compartments.length, X = Float64Array.from(x0, (v) => Math.max(v, 1)), X2 = X.map((v) => 2 * v);
  for (const t of [0, 1.7]) {
    const d1 = M._evalDerived(X, t).slice(), d2 = M._evalDerived(X2, t).slice();
    for (const f of M.flows) {
      const r1 = f.fn(X, M._p, d1, t), r2 = f.fn(X2, M._p, d2, t);
      if (!isFinite(r1) || !isFinite(r2)) return false;
      if (Math.abs(r2 - 2 * r1) > 1e-7 * Math.max(1e-12, Math.abs(r2) + Math.abs(r1))) return false;
    }
  }
  return true;
}

function applyOverrides(M, overrides) {
  if (!overrides) return;
  for (const [k, v] of Object.entries(overrides)) {
    const j = M.params.findIndex((p) => p.name === k);
    if (j >= 0 && isFinite(v)) M._p[j] = v;
  }
}
// infectious compartments that are tested; default: those in the population of the first compartment
function testedCompartments(M, names) {
  if (Array.isArray(names) && names.length) return names.map((n) => M.compartments.indexOf(n)).filter((c) => c >= 0 && M.infectious.includes(c));
  const g = populationsOf(M).find((gr) => gr.includes(0)) || [];
  const inG = M.infectious.filter((c) => g.includes(c));
  return inG.length ? inG : M.infectious.slice();
}
// compartments in the populations that are tested (isolation and tracing act only there)
function scopeOf(M, tested) {
  const pops = populationsOf(M), sc = new Set();
  for (const g of pops) if (g.some((c) => tested.includes(c))) g.forEach((c) => sc.add(c));
  return sc;
}
// interventions in a uniform shape with defaults
function normInterventions(iv, M) {
  iv = iv || {};
  const L = iv.lockdown || {}, V = iv.vaccination || {}, I = iv.isolation || {}, T = iv.tracing || {};
  return {
    lockdown: { enabled: !!L.enabled, mode: L.mode === "threshold" ? "threshold" : "time", t_start: +L.t_start || 0, t_end: L.t_end == null ? Infinity : +L.t_end, on_above: +L.on_above || 0, off_below: +L.off_below || 0, reduction: Math.min(1, Math.max(0, +L.reduction || 0)) },
    vaccination: { enabled: !!V.enabled && M.compartments.includes(V.from) && M.compartments.includes(V.to), from: M.compartments.indexOf(V.from), to: M.compartments.indexOf(V.to), doses_per_day: Math.max(0, +V.doses_per_day || 0), efficacy: Math.min(1, Math.max(0, V.efficacy == null ? 1 : +V.efficacy)), t_start: +V.t_start || 0, t_end: V.t_end == null ? Infinity : +V.t_end, target_susceptible_only: !!V.target_susceptible_only },
    isolation: { enabled: !!I.enabled, detect_prob: Math.min(1, Math.max(0, +I.detect_prob || 0)), detect_delay: Math.max(0, +I.detect_delay || 0), effectiveness: Math.min(1, Math.max(0, I.effectiveness == null ? 1 : +I.effectiveness)), tested: testedCompartments(M, I.compartments) },
    tracing: { enabled: !!T.enabled && !!I.enabled, forward: T.forward !== false, backward: !!T.backward, prob: Math.min(1, Math.max(0, +T.prob || 0)), delay: Math.max(0, +T.delay || 0), recursive: !!T.recursive },
  };
}

// minimal binary heap of scheduled events, ordered by (t, seq)
function makeHeap() {
  const h = []; let seq = 0;
  const less = (a, b) => a.t < b.t || (a.t === b.t && a.s < b.s);
  return {
    get size() { return h.length; }, peek: () => h[0],
    push(ev) { ev.s = seq++; h.push(ev); let i = h.length - 1; while (i > 0) { const p = (i - 1) >> 1; if (!less(h[i], h[p])) break; [h[i], h[p]] = [h[p], h[i]]; i = p; } },
    pop() { const top = h[0], last = h.pop(); if (h.length) { h[0] = last; let i = 0; for (;;) { const l = 2 * i + 1, r = l + 1; let m = i; if (l < h.length && less(h[l], h[m])) m = l; if (r < h.length && less(h[r], h[m])) m = r; if (m === i) break; [h[i], h[m]] = [h[m], h[i]]; i = m; } } return top; },
  };
}

function createEngine(sc) {
  let M = buildModel(sc.model_text);
  applyOverrides(M, sc.param_overrides);
  M = withScale(M, sc.system_scale);
  const errs = validateScenario(sc, M);
  if (errs.length) throw new Error(errs.join(" "));
  const names = M.compartments, C = names.length;
  const flows = M.flows, F = flows.length;
  const P = M._p, evalDerived = M._evalDerived;
  const cap = sc.population.capacity;
  const rng = makeRng(sc.seed == null ? 1 : sc.seed);
  const tMax = sc.stopping.t_max;
  const stopNoInf = !!sc.stopping.stop_when_no_infected;
  const cumStop = sc.stopping.cumulative_infections > 0 ? sc.stopping.cumulative_infections : Infinity;
  const dtRec = sc.output_interval;
  const stopIdx = (sc.stop_compartments && sc.stop_compartments.length ? sc.stop_compartments.map((n) => names.indexOf(n)) : M.infectedDefault);
  const infIdx = M.infectious, isInf = new Uint8Array(C), isInfected = new Uint8Array(C);
  infIdx.forEach((c) => (isInf[c] = 1));
  (stopIdx.length ? stopIdx : M.infectedDefault).forEach((c) => (isInfected[c] = 1));
  infIdx.forEach((c) => (isInfected[c] = 1));
  const timeDep = M.timeDependent;
  const IV = normInterventions(sc.interventions, M);
  const pops = populationsOf(M);
  const tested = new Uint8Array(C); IV.isolation.tested.forEach((c) => (tested[c] = 1));
  const scopeSet = scopeOf(M, IV.isolation.tested), inScope = new Uint8Array(C); scopeSet.forEach((c) => (inScope[c] = 1));
  const vacPop = IV.vaccination.enabled ? pops.find((g) => g.includes(IV.vaccination.from)) : null;

  const state = new Uint8Array(cap).fill(EMPTY);
  const members = names.map(() => new Int32Array(cap));
  const cnt = new Int32Array(C), xs = new Float64Array(C), xsEff = new Float64Array(C);
  const pos = new Int32Array(cap);
  const free = new Int32Array(cap); let freeN = 0;
  // isolation and infection genealogy
  const iso = new Uint8Array(cap), isoCnt = new Int32Array(C);
  const episode = new Int32Array(cap), infectorOf = new Int32Array(cap).fill(-1), infectorEp = new Int32Array(cap).fill(-1), head = new Int32Array(cap).fill(-1);
  let lkN = 0, lkCap = 1 << 14, lkChild = new Int32Array(lkCap), lkChildEp = new Int32Array(lkCap), lkParentEp = new Int32Array(lkCap), lkNext = new Int32Array(lkCap);
  function addLink(parent, child) {
    if (lkN >= lkCap) {
      const nc = lkCap * 2, g = (A) => { const B = new Int32Array(nc); B.set(A); return B; };
      lkChild = g(lkChild); lkChildEp = g(lkChildEp); lkParentEp = g(lkParentEp); lkNext = g(lkNext); lkCap = nc;
    }
    lkChild[lkN] = child; lkChildEp[lkN] = episode[child]; lkParentEp[lkN] = episode[parent]; lkNext[lkN] = head[parent]; head[parent] = lkN; lkN++;
  }

  function add(a, c) { state[a] = c; pos[a] = cnt[c]; members[c][cnt[c]++] = a; xs[c] = cnt[c]; if (iso[a]) { if (isInfected[c]) isoCnt[c]++; else iso[a] = 0; } }
  function remove(a) {
    const c = state[a], p = pos[a], arr = members[c], last = arr[cnt[c] - 1];
    arr[p] = last; pos[last] = p; cnt[c]--; xs[c] = cnt[c]; state[a] = EMPTY;
    if (iso[a]) isoCnt[c]--;
  }

  // random placement of the initial population among the capacity slots
  const perm = new Int32Array(cap);
  for (let i = 0; i < cap; i++) perm[i] = i;
  for (let i = cap - 1; i > 0; i--) { const j = Math.floor(rng() * (i + 1)); const x = perm[i]; perm[i] = perm[j]; perm[j] = x; }
  let k = 0;
  for (let c = 0; c < C; c++) { const n0 = sc.initial[names[c]] || 0; for (let m = 0; m < n0; m++, k++) add(perm[k], c); }
  for (let i = cap - 1; i >= k; i--) free[freeN++] = perm[i];

  // event log (growable typed arrays)
  const LOG_CAP = 5000000;
  let logN = 0, logCap = 1 << 16, logTruncated = false;
  let lt = new Float64Array(logCap), la = new Int32Array(logCap), lf = new Uint8Array(logCap), lto = new Uint8Array(logCap), lby = new Int32Array(logCap);
  function logEvent(t, a, f, to, by) {
    if (logN >= logCap) {
      if (logCap >= LOG_CAP) { logTruncated = true; return; }
      const nc = Math.min(logCap * 2, LOG_CAP);
      const g = (A, T) => { const B = new T(nc); B.set(A); return B; };
      lt = g(lt, Float64Array); la = g(la, Int32Array); lf = g(lf, Uint8Array); lto = g(lto, Uint8Array); lby = g(lby, Int32Array); logCap = nc;
    }
    lt[logN] = t; la[logN] = a; lf[logN] = f; lto[logN] = to; lby[logN] = by; logN++;
  }

  // scheduled events: detection, tracing, and rate switches (intervention windows)
  const heap = makeHeap();
  const stats = { detected: 0, tracedFound: 0, tracedMissed: 0, tracedAlready: 0, tracedRecovered: 0, doses: 0, vaccinated: 0, lockdownOn: false, lockdownDays: 0, lockdownSince: 0 };
  if (IV.lockdown.enabled && IV.lockdown.mode === "time") { heap.push({ t: IV.lockdown.t_start, type: "switch" }); if (isFinite(IV.lockdown.t_end)) heap.push({ t: IV.lockdown.t_end, type: "switch" }); }
  if (IV.vaccination.enabled) { heap.push({ t: IV.vaccination.t_start, type: "switch" }); if (isFinite(IV.vaccination.t_end)) heap.push({ t: IV.vaccination.t_end, type: "switch" }); }
  function scheduleDetection(a, tNow) {
    if (!IV.isolation.enabled || iso[a] || !tested[state[a]] || !(rng() < IV.isolation.detect_prob)) return;
    const d = IV.isolation.detect_delay > 0 ? -Math.log(1 - rng()) * IV.isolation.detect_delay : 0;
    heap.push({ t: tNow + d, type: "detect", a, ep: episode[a] });
  }
  for (let c = 1; c < C; c++) for (let m = 0; m < cnt[c]; m++) {
    const a = members[c][m]; episode[a] = 1; logEvent(0, a, 0, c, BY.SEED);
    if (isInf[c]) scheduleDetection(a, 0);
  }

  // time series on a regular grid
  const sT = [], sCounts = [], sInc = [], sCum = [];
  let t = 0, recK = 0, inc = 0, cum = 0, events = 0, done = false, reason = "", pendingTn = -1;
  const sumOf = (idx) => { let s = 0; for (const c of idx) s += cnt[c]; return s; };
  let peakI = sumOf(infIdx), peakT = 0;
  function record(tt) { sT.push(tt); sCounts.push(Array.from(cnt)); sInc.push(inc); sCum.push(cum); inc = 0; }
  record(0); recK = 1;
  function flushTo(x) { while (recK * dtRec <= x + 1e-9 && recK * dtRec <= tMax + 1e-9) { record(recK * dtRec); recK++; } }
  function finish(r) { done = true; reason = r; if (stats.lockdownOn) stats.lockdownDays += t - stats.lockdownSince; flushTo(t); if (sT[sT.length - 1] < t - 1e-9) record(t); }
  function checkStops() {
    if (stopNoInf && stopIdx.length && sumOf(stopIdx) === 0) { finish("Epidemic over: no infected individuals left"); return true; }
    if (cum >= cumStop) { finish(`Reached ${cumStop.toLocaleString("en-US")} cumulative infections`); return true; }
    let alive = 0; for (let c = 0; c < C; c++) alive += cnt[c];
    if (alive === 0) { finish("Population died out"); return true; }
    return false;
  }
  function lockdownActive(tt) {
    const L = IV.lockdown; if (!L.enabled) return false;
    return L.mode === "time" ? tt >= L.t_start && tt < L.t_end : stats.lockdownOn;
  }
  function updateThresholdLockdown(tt) {
    const L = IV.lockdown; if (!L.enabled || L.mode !== "threshold") return;
    const prev = sumOf(infIdx);
    if (!stats.lockdownOn && prev > L.on_above) { stats.lockdownOn = true; stats.lockdownSince = tt; logEvent(tt, -1, OUTSIDE, OUTSIDE, BY.LOCK_ON); }
    else if (stats.lockdownOn && prev < L.off_below) { stats.lockdownOn = false; stats.lockdownDays += tt - stats.lockdownSince; logEvent(tt, -1, OUTSIDE, OUTSIDE, BY.LOCK_OFF); }
  }
  updateThresholdLockdown(0);
  checkStops();

  // rates
  const rates = new Float64Array(F);
  let dEff = new Float64Array(0), vacRate = 0, isoTotal = 0;
  function computeRates(tt) {
    isoTotal = 0; for (let c = 0; c < C; c++) isoTotal += isoCnt[c];
    let dTrue = evalDerived(xs, tt);
    if (isoTotal > 0) {
      const eff = IV.isolation.effectiveness;
      for (let c = 0; c < C; c++) xsEff[c] = xs[c] - (isInf[c] ? eff * isoCnt[c] : 0);
      dTrue = dTrue.slice();
      dEff = evalDerived(xsEff, tt).slice();
    }
    const lockMul = lockdownActive(tt) ? 1 - IV.lockdown.reduction : 1;
    let R = 0;
    for (let j = 0; j < F; j++) {
      const f = flows[j];
      let r;
      if (f.from >= 0 && cnt[f.from] === 0) r = 0;
      else if (f.kind === "infection") r = (isoTotal > 0 ? f.fn(xsEff, P, dEff, tt) : f.fn(xs, P, dTrue, tt)) * lockMul;
      else r = f.fn(xs, P, dTrue, tt);
      if (!(r > 0)) r = 0;
      rates[j] = r; R += r;
    }
    vacRate = 0;
    const V = IV.vaccination;
    if (V.enabled && tt >= V.t_start && tt < V.t_end && V.doses_per_day > 0) {
      const pool = V.target_susceptible_only ? cnt[V.from] : vacPop.reduce((s, c) => s + cnt[c], 0);
      if (pool > 0) vacRate = V.doses_per_day;
    }
    return R + vacRate;
  }
  // infector: compartment c drawn with weight x_c * (r(x + e_c) - r(x)), then a member;
  // isolated members transmit with probability (1 - effectiveness)
  function pickInfector(f, tt) {
    if (!f.infectors.length) return -1;
    const X = isoTotal > 0 ? xsEff : xs;
    const r0 = f.fn(X, P, evalDerived(X, tt), tt);
    let W = 0; const w = [];
    for (const c of f.infectors) {
      if (cnt[c] === 0) { w.push(0); continue; }
      // marginal contribution of c with totals held fixed: move one person from c to a non-infector k
      const k = f.comp[c];
      let wc;
      if (k >= 0) { X[c] -= 1; X[k] += 1; const r1 = f.fn(X, P, evalDerived(X, tt), tt); X[c] += 1; X[k] -= 1; wc = X[c] * (r0 - r1); }
      else { X[c] += 1; const r1 = f.fn(X, P, evalDerived(X, tt), tt); X[c] -= 1; wc = X[c] * (r1 - r0); }
      wc = Math.max(0, wc); w.push(wc); W += wc;
    }
    if (!(W > 0)) return -1;
    let u = rng() * W, i = 0;
    while (i < w.length - 1 && u >= w[i]) { u -= w[i]; i++; }
    const c = f.infectors[i], eff = IV.isolation.effectiveness;
    for (let tries = 0; tries < 64; tries++) {
      const m = members[c][Math.floor(rng() * cnt[c])];
      if (!iso[m] || rng() >= eff) return m;
    }
    return members[c][Math.floor(rng() * cnt[c])];
  }
  function isolate(a, tt, code) { iso[a] = 1; isoCnt[state[a]]++; logEvent(tt, a, state[a], state[a], code); }
  function traceFrom(a, tt) {
    const T = IV.tracing; if (!T.enabled) return;
    if (T.forward) for (let l = head[a]; l >= 0; l = lkNext[l]) if (lkParentEp[l] === episode[a] && inScope[state[lkChild[l]] === EMPTY ? 0 : state[lkChild[l]]] && rng() < T.prob) heap.push({ t: tt + T.delay, type: "trace", a: lkChild[l], ep: lkChildEp[l] });
    if (T.backward && infectorOf[a] >= 0 && inScope[state[infectorOf[a]] === EMPTY ? 0 : state[infectorOf[a]]] && rng() < T.prob) heap.push({ t: tt + T.delay, type: "trace", a: infectorOf[a], ep: infectorEp[a] });
  }
  function processScheduled(ev, tt) {
    if (ev.type === "detect") {
      const a = ev.a;
      if (episode[a] === ev.ep && state[a] !== EMPTY && isInfected[state[a]] && !iso[a]) { isolate(a, tt, BY.DETECTED); stats.detected++; traceFrom(a, tt); }
    } else if (ev.type === "trace") {
      const a = ev.a;
      if (episode[a] === ev.ep && state[a] !== EMPTY && isInfected[state[a]] && inScope[state[a]] && !iso[a]) { isolate(a, tt, BY.TRACED); stats.tracedFound++; if (IV.tracing.recursive) traceFrom(a, tt); }
      else if (inScope[state[a] === EMPTY ? 0 : state[a]] || state[a] === EMPTY) { stats.tracedMissed++; if (episode[a] === ev.ep && iso[a]) stats.tracedAlready++; else stats.tracedRecovered++; }
    }
    // "switch": nothing to do; rates are recomputed after any scheduled event
  }

  // time-dependent rates are evaluated at the start of their 0.01-day step
  // (integer step index, so frame boundaries never shift a step through round-off)
  let piece = 0;
  const rateTime = (tt) => (timeDep ? piece * TIME_STEP : tt);
  function advance(tTarget, maxEv) {
    let ev = 0;
    while (!done && ev < maxEv && t < tTarget) {
      const R = computeRates(rateTime(t));
      const lim = Math.min(tTarget, tMax);
      const nextS = heap.size ? heap.peek().t : Infinity;
      if (R <= 0) {
        // nothing happens until the next scheduled event, rate switch or time step
        let nb = Math.min(nextS, timeDep ? (piece + 1) * TIME_STEP : Infinity);
        if (!isFinite(nb)) { finish("No further events possible"); break; }
        if (nb > lim) { flushTo(lim); t = lim; if (lim >= tMax) finish("Reached the time limit"); break; }
        flushTo(nb); t = nb;
        if (timeDep && nb >= (piece + 1) * TIME_STEP - 1e-12) piece++;
        while (heap.size && heap.peek().t <= t) processScheduled(heap.pop(), t);
        updateThresholdLockdown(t);
        if (t >= tMax) { finish("Reached the time limit"); break; }
        continue;
      }
      const tn = pendingTn >= 0 ? pendingTn : t - Math.log(1 - rng()) / R;
      // scheduled events (detection, tracing, rate switches) come first if earlier
      if (nextS < tn && nextS <= lim) {
        pendingTn = -1; flushTo(nextS); t = Math.max(t, nextS);
        while (heap.size && heap.peek().t <= t) processScheduled(heap.pop(), t);
        updateThresholdLockdown(t);
        if (checkStops()) break;
        continue;
      }
      if (timeDep) { // rates are piecewise constant on a fixed grid: never step over a grid point
        const nb = (piece + 1) * TIME_STEP;
        if (tn > nb && nb <= lim) { pendingTn = -1; flushTo(nb); t = nb; piece++; if (nb >= tMax) { finish("Reached the time limit"); break; } continue; }
      }
      if (tn > lim) {
        pendingTn = tn; flushTo(lim); t = lim;
        if (lim >= tMax) finish("Reached the time limit");
        break;
      }
      pendingTn = -1;
      flushTo(tn); t = tn;
      let u = rng() * R;
      if (u >= R - vacRate) { // vaccination event
        const V = IV.vaccination;
        let a;
        if (V.target_susceptible_only) a = members[V.from][Math.floor(rng() * cnt[V.from])];
        else {
          const tot = vacPop.reduce((s, c) => s + cnt[c], 0);
          let v = Math.floor(rng() * tot), ci = 0;
          while (v >= cnt[vacPop[ci]]) { v -= cnt[vacPop[ci]]; ci++; }
          a = members[vacPop[ci]][v];
        }
        stats.doses++;
        if (state[a] === V.from && rng() < V.efficacy) { remove(a); add(a, V.to); logEvent(t, a, V.from, V.to, BY.VACCINATION); stats.vaccinated++; }
        events++; ev++;
        if (checkStops()) break;
        continue;
      }
      let j = 0;
      while (j < F - 1 && u >= rates[j]) { u -= rates[j]; j++; }
      while (rates[j] === 0 && j > 0) j--; // guard against round-off at the end of the list
      const f = flows[j];
      let a, by = BY.TRANSITION;
      if (f.from < 0) {
        if (freeN === 0) { finish("Capacity reached: no free slot for a new individual. Raise the capacity."); break; }
        a = free[--freeN]; iso[a] = 0; head[a] = -1; episode[a] = 0; infectorOf[a] = -1;
        add(a, f.to);
      } else {
        a = members[f.from][Math.floor(rng() * cnt[f.from])];
        if (f.kind === "infection") {
          by = pickInfector(f, rateTime(t)); inc++; cum++;
          if (by < 0) by = BY.INFECTION_UNKNOWN;
          episode[a]++; infectorOf[a] = by >= 0 ? by : -1; infectorEp[a] = by >= 0 ? episode[by] : -1;
          if (by >= 0) addLink(by, a);
        }
        remove(a);
        if (f.to >= 0) add(a, f.to); else { iso[a] = 0; free[freeN++] = a; }
      }
      logEvent(t, a, f.from < 0 ? OUTSIDE : f.from, f.to < 0 ? OUTSIDE : f.to, by);
      if (f.to >= 0 && isInf[f.to] && !(f.from >= 0 && isInf[f.from])) scheduleDetection(a, t);
      events++; ev++;
      const Ii = sumOf(infIdx); if (Ii > peakI) { peakI = Ii; peakT = t; }
      updateThresholdLockdown(t);
      if (checkStops()) break;
    }
    return ev;
  }

  const nm = (c) => (c === OUTSIDE ? "outside" : names[c]);
  const KIND = { [-1]: "transition", [-2]: "seed", [-3]: "vaccination", [-4]: "infection", [-10]: "detected_isolated", [-11]: "traced_isolated", [-12]: "lockdown_on", [-13]: "lockdown_off" };
  function kindOf(i) { if (lby[i] >= 0) return "infection"; if (lby[i] === -1) return lf[i] === OUTSIDE ? "entry" : lto[i] === OUTSIDE ? "exit" : "transition"; return KIND[lby[i]] || "event"; }
  function history(a) {
    const out = [];
    for (let i = 0; i < logN; i++) if (la[i] === a) out.push({ t: lt[i], from: nm(lf[i]), to: nm(lto[i]), by: lby[i], kind: kindOf(i) });
    return out;
  }
  function seriesCSV() {
    const L = ["time," + names.join(",") + ",population,new_infections,cumulative_infections"];
    for (let i = 0; i < sT.length; i++) L.push(+sT[i].toFixed(6) + "," + sCounts[i].join(",") + "," + sCounts[i].reduce((a, b) => a + b, 0) + "," + sInc[i] + "," + sCum[i]);
    return L.join("\n") + "\n";
  }
  function eventCSV() {
    const L = ["time,agent,from,to,event,infector"];
    for (let i = 0; i < logN; i++) L.push(+lt[i].toFixed(6) + "," + (la[i] >= 0 ? la[i] : "") + "," + (lby[i] <= -12 ? "" : nm(lf[i])) + "," + (lby[i] <= -12 ? "" : nm(lto[i])) + "," + kindOf(i) + "," + (lby[i] >= 0 ? lby[i] : ""));
    return L.join("\n") + "\n";
  }
  // events per day (day d covers (d, d+1]) for "infection", "enter:<compartment>" or "detected"
  function dailyEvents(kind, T) {
    const D = Math.ceil(T), out = new Float64Array(D);
    const c = kind.startsWith("enter:") ? names.indexOf(kind.slice(6)) : -1;
    for (let i = 0; i < logN; i++) {
      const tt = lt[i]; if (tt <= 0 || tt > T) continue;
      let hit = false;
      if (kind === "infection") hit = lby[i] >= 0 || lby[i] === BY.INFECTION_UNKNOWN;
      else if (kind === "detected") hit = lby[i] === BY.DETECTED || lby[i] === BY.TRACED;
      else if (c >= 0) hit = lto[i] === c && lf[i] !== c && lby[i] > -10;
      if (hit) out[Math.min(D - 1, Math.ceil(tt) - 1)]++;
    }
    return out;
  }
  // Observation layer: reported counts with reporting probability, gamma delay,
  // aggregation and right truncation at the current time.
  function observe(obs) {
    const r = makeRng((obs.seed == null ? 7 : obs.seed) + 104729);
    const iv = Math.max(1, Math.round(obs.interval || 1)), tEnd = t;
    const nb = Math.max(1, Math.floor(tEnd / iv + 1e-9));
    const truth = new Array(nb).fill(0), observed = new Array(nb).fill(0);
    const kind = obs.event || "infection";
    const c = kind.startsWith("enter:") ? names.indexOf(kind.slice(6)) : -1;
    const p = obs.p_report == null ? 1 : obs.p_report;
    let lineList = [];
    for (let i = 0; i < logN; i++) {
      const tt = lt[i]; if (tt <= 0) continue;
      let hit = false;
      if (kind === "infection") hit = lby[i] >= 0 || lby[i] === BY.INFECTION_UNKNOWN;
      else if (kind === "detected") hit = lby[i] === BY.DETECTED || lby[i] === BY.TRACED;
      else if (c >= 0) hit = lto[i] === c && lf[i] !== c && lby[i] > -10;
      if (!hit) continue;
      const bt = Math.floor((tt - 1e-12) / iv); if (bt < nb) truth[bt]++;
      if (!(r() < p)) continue;
      const rt = tt + sampleDelay(r, obs.delay_mean, obs.delay_sd);
      if (rt > tEnd) continue; // not yet reported at the time of analysis
      const br = Math.floor((rt - 1e-12) / iv); if (br < nb) observed[br]++;
      if (lineList.length < 200000) lineList.push([la[i], +tt.toFixed(4), +rt.toFixed(4)]);
    }
    return { t: truth.map((_, k) => (k + 1) * iv), truth, observed, interval: iv, tEnd, kind, lineList };
  }
  function viewState() {
    const v = state.slice();
    for (let a = 0; a < cap; a++) if (iso[a] && v[a] !== EMPTY) v[a] |= ISO_FLAG;
    return v;
  }
  return {
    advance, history, seriesCSV, eventCSV, dailyEvents, observe, viewState, state, names, model: M,
    get t() { return t; }, get done() { return done; }, get reason() { return reason; },
    get counts() { return Array.from(cnt); }, get cum() { return cum; }, get events() { return events; },
    get peak() { return { n: peakI, t: peakT }; }, get logTruncated() { return logTruncated; },
    get stats() { let isoNow = 0; for (let c = 0; c < C; c++) isoNow += isoCnt[c]; return Object.assign({}, stats, { isolatedNow: isoNow, lockdownDays: IV.lockdown.enabled && IV.lockdown.mode === "time" ? Math.max(0, Math.min(t, IV.lockdown.t_end) - IV.lockdown.t_start) : stats.lockdownDays + (stats.lockdownOn ? t - stats.lockdownSince : 0), lockdownActive: lockdownActive(t) }); },
    series: { t: sT, counts: sCounts, inc: sInc, cum: sCum },
  };
}

// ---------------------------------------------------------------------------
// Mean-field ODE of the model WITH interventions.
// Without testing/isolation every compartment is one ODE state. With testing and
// isolation, every infected compartment X is split into sub-states:
//   X^u   not (yet) selected for detection
//   X^d   selected for detection, waiting (detected at rate delta = 1/mean delay)
//   X^iso isolated (transmits with weight 1 - effectiveness)
// With forward contact tracing each non-isolated sub-state also carries a link status:
//   0  no link,  L  infected by someone awaiting detection (traced when that person is
//   detected, with probability q),  P  traced, waiting for isolation (rate 1/tracing delay).
// Testing and isolation are exact in the mean field (same exponential detection and
// competing exits as the agent simulation). Forward one-step tracing is an
// approximation (link fires at the infector's detection rate and dies at the mean exit
// rate of people awaiting detection). Backward and recursive tracing have no closed ODE.
// ---------------------------------------------------------------------------
function buildInterventionSystem(M, IV, stopIdx) {
  const C = M.compartments.length;
  const isInf = new Uint8Array(C), isInfd = new Uint8Array(C);
  M.infectious.forEach((c) => (isInf[c] = 1));
  ((stopIdx && stopIdx.length) ? stopIdx : M.infectedDefault).forEach((c) => (isInfd[c] = 1));
  M.infectious.forEach((c) => (isInfd[c] = 1));
  const I = IV.isolation, T = IV.tracing;
  const isoOn = I.enabled, p = I.detect_prob, eps = I.effectiveness, delay = I.detect_delay;
  const delta = delay > 0 ? 1 / delay : 0;
  const fwd = isoOn && T.enabled && T.forward, q = T.prob, tau = T.delay;
  const linkSet = fwd ? (tau > 0 ? ["0", "L", "P"] : ["0", "L"]) : ["0"];
  const states = [], idx = [...Array(C)].map(() => ({})), expanded = new Uint8Array(C);
  const tested = new Uint8Array(C); (I.tested || []).forEach((c) => (tested[c] = 1));
  const scope = isoOn ? scopeOf(M, I.tested || []) : new Set();
  for (let c = 0; c < C; c++) {
    if (!isoOn || !isInfd[c] || !scope.has(c)) { idx[c]["*"] = states.length; states.push({ c, det: "u", link: "0", iso: false, key: "*" }); continue; }
    expanded[c] = 1;
    const dets = tested[c] && p > 0 && delay > 0 ? ["u", "d"] : ["u"];
    for (const det of dets) for (const link of linkSet) { idx[c][det + link] = states.length; states.push({ c, det, link, iso: false, key: det + link }); }
    idx[c].iso = states.length; states.push({ c, det: null, link: null, iso: true, key: "iso" });
  }
  const dest = (c, det, link, iso) => {
    if (!expanded[c]) return idx[c]["*"];
    if (iso) return idx[c].iso;
    const dd = det === "d" && idx[c]["d" + link] !== undefined ? "d" : "u";
    return idx[c][dd + (linkSet.includes(link) ? link : "0")];
  };
  const exact = !(T.enabled && (T.backward || T.recursive)) ;
  return { C, states, idx, expanded, isInf, isInfd, tested, isoOn, p, eps, delay, delta, fwd, q, tau, linkSet, dest, exact,
    approximate: fwd ? (T.backward || T.recursive ? "none" : "forward") : "exact" };
}

function solveODE(sc, model) {
  let M = model || buildModel(sc.model_text);
  if (!model && sc.param_overrides) applyOverrides(M, sc.param_overrides);
  M = withScale(M, sc.system_scale);
  const names = M.compartments, C = names.length, P = M._p;
  const T = sc.stopping.t_max, dt = sc.output_interval;
  const IV = normInterventions(sc.interventions, M);
  const stopIdx = sc.stop_compartments && sc.stop_compartments.length ? sc.stop_compartments.map((n) => names.indexOf(n)).filter((i) => i >= 0) : M.infectedDefault;
  const SYS = buildInterventionSystem(M, IV, stopIdx);
  const { states, isInf, expanded, eps, delta, fwd, q, tau, dest } = SYS;
  const nS = states.length;
  const infIdx = M.infectious;
  const vacPop = IV.vaccination.enabled ? populationsOf(M).find((g) => g.includes(IV.vaccination.from)) : null;
  const flowsArr = M.flows, nF = flowsArr.length, V = IV.vaccination, L = IV.lockdown;
  let lockOn = false;
  const lockActive = (t) => (L.enabled ? (L.mode === "time" ? t >= L.t_start && t < L.t_end : lockOn) : false);
  const statesOf = [...Array(C)].map((_, c) => states.map((s, i) => (s.c === c ? i : -1)).filter((i) => i >= 0));
  const X = new Float64Array(C), Xeff = new Float64Array(C), Dc = new Float64Array(C), exitD = new Float64Array(C);
  const phi = new Float64Array(nF);
  // RHS on the expanded state (+ cumulative infections + C cumulative entries)
  const S = nS + 1 + C;
  const f = (x, t, d) => {
    d.fill(0);
    let anyIso = false;
    for (let c = 0; c < C; c++) { let tot = 0, dsum = 0; for (const i of statesOf[c]) { tot += x[i]; if (states[i].det === "d") dsum += x[i]; } X[c] = tot; Dc[c] = dsum; Xeff[c] = tot; exitD[c] = 0; }
    for (let c = 0; c < C; c++) if (expanded[c] && isInf[c]) { const vi = x[SYS.idx[c].iso]; if (vi > 0) { Xeff[c] -= eps * vi; anyIso = true; } }
    const dTrue = M._evalDerived(X, t).slice();
    const dEff = anyIso ? M._evalDerived(Xeff, t).slice() : dTrue;
    const lm = lockActive(t) ? 1 - L.reduction : 1;
    // share of new infections caused by people awaiting detection (forward tracing links)
    if (fwd) for (let j = 0; j < nF; j++) {
      const fl = flowsArr[j]; phi[j] = 0;
      if (fl.kind !== "infection" || !fl.infectors.length) continue;
      const r0 = fl.fn(Xeff, P, M._evalDerived(Xeff, t), t);
      let W = 0, Wd = 0;
      for (const c of fl.infectors) {
        if (!(Xeff[c] > 0)) continue;
        const h = 1e-4 * (1 + Xeff[c]), k = fl.comp[c];
        let w;
        if (k >= 0) { Xeff[c] -= h; Xeff[k] += h; const r1 = fl.fn(Xeff, P, M._evalDerived(Xeff, t), t); Xeff[c] += h; Xeff[k] -= h; w = (Xeff[c] * (r0 - r1)) / h; }
        else { Xeff[c] += h; const r1 = fl.fn(Xeff, P, M._evalDerived(Xeff, t), t); Xeff[c] -= h; w = (Xeff[c] * (r1 - r0)) / h; }
        w = Math.max(0, w); W += w; Wd += w * (Dc[c] / Xeff[c]);
      }
      phi[j] = W > 0 ? Math.min(1, Wd / W) : 0;
    }
    for (let j = 0; j < nF; j++) {
      const fl = flowsArr[j];
      if (fl.from >= 0 && !(X[fl.from] > 0)) continue;
      let r = fl.kind === "infection" ? fl.fn(Xeff, P, dEff, t) * lm : fl.fn(X, P, dTrue, t);
      if (!(r > 0)) continue;
      if (fl.kind === "infection") d[nS] += r;
      if (fl.to >= 0) d[nS + 1 + fl.to] += r;
      // where the flow comes from (sub-states in proportion to their size)
      const parts = [];
      if (fl.from < 0) parts.push([null, r]);
      else for (const i of statesOf[fl.from]) { if (!(x[i] > 0)) continue; const a = (r * x[i]) / X[fl.from]; d[i] -= a; parts.push([states[i], a]); }
      if (fl.to < 0) { if (fl.from >= 0 && expanded[fl.from]) for (const [s, a] of parts) if (s && s.det === "d") exitD[fl.from] += a; continue; }
      const to = fl.to;
      if (fl.from >= 0 && expanded[fl.from] && !SYS.isInfd[to]) for (const [s, a] of parts) if (s && s.det === "d") exitD[fl.from] += a;
      if (!expanded[to]) { d[SYS.idx[to]["*"]] += r; continue; }
      const fromInf = fl.from >= 0 && isInf[fl.from];
      for (const [s, a] of parts) {
        if (s && s.iso) { d[SYS.idx[to].iso] += a; continue; }
        const det = s ? s.det : "u", link = s ? s.link : "0";
        const links = fl.kind === "infection" && fwd && !(fl.from >= 0 && expanded[fl.from]) ? [["L", phi[j]], ["0", 1 - phi[j]]] : [[link, 1]];
        let dets;
        if (det === "d") dets = [["d", 1]];
        else if (SYS.tested[to] && !fromInf && SYS.isoOn) dets = SYS.delay > 0 ? [["d", SYS.p], ["u", 1 - SYS.p]] : [["iso", SYS.p], ["u", 1 - SYS.p]];
        else dets = [["u", 1]];
        for (const [dd, pd] of dets) for (const [ll, pl] of links) { if (!(pd * pl > 0)) continue; d[dd === "iso" ? SYS.idx[to].iso : dest(to, dd, ll, false)] += a * pd * pl; }
      }
    }
    // detection, link firing and tracing inside the expanded compartments
    if (SYS.isoOn) {
      let Dtot = 0, Ex = 0; for (let c = 0; c < C; c++) { Dtot += Dc[c]; Ex += exitD[c]; }
      const omega = Dtot > 0 ? Ex / Dtot : 0; // mean rate at which people awaiting detection leave the infected states
      for (let i = 0; i < nS; i++) {
        const s = states[i], v = x[i];
        if (s.iso || !(v > 0) || !expanded[s.c]) continue;
        if (s.det === "d" && delta > 0) { const a = delta * v; d[i] -= a; d[SYS.idx[s.c].iso] += a; }
        if (s.link === "L") {
          const fire = delta * v, die = omega * v;
          d[i] -= fire + die;
          d[dest(s.c, s.det, "0", false)] += fire * (1 - q) + die;
          if (tau > 0) d[dest(s.c, s.det, "P", false)] += fire * q; else d[SYS.idx[s.c].iso] += fire * q;
        }
        if (s.link === "P" && tau > 0) { const a = v / tau; d[i] -= a; d[SYS.idx[s.c].iso] += a; }
      }
    }
    if (V.enabled && t >= V.t_start && t < V.t_end && X[V.from] > 0) {
      let pool = 0; if (V.target_susceptible_only) pool = X[V.from]; else for (const c of vacPop) pool += Math.max(0, X[c]);
      const r = pool > 0 ? V.doses_per_day * V.efficacy * Math.min(1, X[V.from] / pool) * Math.min(1, X[V.from]) : 0;
      if (r > 0) {
        for (const i of statesOf[V.from]) { const a = (r * x[i]) / X[V.from]; d[i] -= a; d[expanded[V.to] ? (states[i].iso ? SYS.idx[V.to].iso : dest(V.to, states[i].det, states[i].link, false)) : SYS.idx[V.to]["*"]] += a; }
        d[nS + 1 + V.to] += r;
      }
    }
  };
  const x = new Float64Array(S);
  names.forEach((n, c) => {
    const v = sc.initial[n] || 0;
    if (!expanded[c]) x[SYS.idx[c]["*"]] = v;
    else if (SYS.tested[c] && SYS.isoOn && SYS.p > 0) { if (SYS.delay > 0) { x[dest(c, "d", "0", false)] = SYS.p * v; } else x[SYS.idx[c].iso] = SYS.p * v; x[dest(c, "u", "0", false)] += (1 - SYS.p) * v; }
    else x[dest(c, "u", "0", false)] = v;
  });
  const maxRate = Math.max(1, delta, tau > 0 ? 1 / tau : 0);
  const steps = Math.max(1, Math.ceil(dt / Math.min(dt, T / 4000, 0.1, 0.5 / maxRate)));
  const h = dt / steps;
  const k1 = new Float64Array(S), k2 = new Float64Array(S), k3 = new Float64Array(S), k4 = new Float64Array(S), tmp = new Float64Array(S);
  const totals = () => { const o = new Array(C).fill(0); for (let i = 0; i < nS; i++) o[states[i].c] += x[i]; return o; };
  const isoTot = () => { let s = 0; for (let i = 0; i < nS; i++) if (states[i].iso) s += x[i]; return s; };
  const out = { t: [0], x: [totals()], inc: [0], ent: [new Array(C).fill(0)], isolated: [isoTot()], system: SYS };
  let prevCum = 0, tt = 0;
  const prevEnt = new Float64Array(C);
  const K = Math.floor(T / dt + 1e-9);
  for (let k = 1; k <= K; k++) {
    for (let st = 0; st < steps; st++) {
      if (L.enabled && L.mode === "threshold") {
        let prev = 0; for (let i = 0; i < nS; i++) if (isInf[states[i].c]) prev += x[i];
        if (!lockOn && prev > L.on_above) lockOn = true; else if (lockOn && prev < L.off_below) lockOn = false;
      }
      f(x, tt, k1);
      for (let i = 0; i < S; i++) tmp[i] = x[i] + (h / 2) * k1[i];
      f(tmp, tt + h / 2, k2);
      for (let i = 0; i < S; i++) tmp[i] = x[i] + (h / 2) * k2[i];
      f(tmp, tt + h / 2, k3);
      for (let i = 0; i < S; i++) tmp[i] = x[i] + h * k3[i];
      f(tmp, tt + h, k4);
      for (let i = 0; i < S; i++) x[i] += (h / 6) * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
      tt += h;
    }
    out.t.push(k * dt); out.x.push(totals()); out.isolated.push(isoTot());
    out.inc.push(x[nS] - prevCum); prevCum = x[nS];
    const e = new Array(C); for (let c = 0; c < C; c++) { e[c] = x[nS + 1 + c] - prevEnt[c]; prevEnt[c] = x[nS + 1 + c]; }
    out.ent.push(e);
  }
  return out;
}

if (typeof module !== "undefined") module.exports = { createEngine, solveODE, validateScenario, makeRng, withScale, isScaleFree };
