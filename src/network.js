// ---------------------------------------------------------------------------
// Contact networks: generators and an individual-based simulation on a network.
//
// Infection flows act along edges. For an infection flow f (S -> target) and an
// infector compartment c, the per-contact transmission rate is matched to the
// mean field:  tau_{f,c} = h_{f,c} N / <k>,  where h_{f,c} is the hazard that one
// infector in c exerts on one susceptible under homogeneous mixing (dr_f/dx_c / x_S
// at the initial state, totals held fixed) and <k> the mean degree. For
// frequency-dependent transmission beta S I / N this gives tau = beta / <k>.
// Time dependence of the rate (seasonality, step functions) is kept as a factor
// m_f(t) = r_f(x0, t) / r_f(x0, 0). All other flows act on individuals at the
// per-capita rate of the model, exactly as in the homogeneous engine.
// Networks need a closed population (no entries or exits).
// ---------------------------------------------------------------------------

const NET_TYPES = {
  random: "Random (configuration model)", lattice: "Lattice", smallworld: "Small-world (Watts-Strogatz)",
  spatial: "Spatial (nearest contacts)", scalefree: "Scale-free (Barabasi-Albert)", tree: "Tree-like (branching process)",
};
const DEG_DISTS = { fixed: "Fixed", poisson: "Poisson", geometric: "Geometric", negbin: "Negative binomial", binomial: "Binomial", powerlaw: "Power law" };

function poissonSample(rng, m) {
  if (m <= 0) return 0;
  if (m > 40) return Math.max(0, Math.round(m + Math.sqrt(m) * gaussian(rng)));
  const L = Math.exp(-m); let k = 0, p = 1;
  do { k++; p *= rng(); } while (p > L);
  return k - 1;
}
// degree (or offspring) distribution; D = { dist, mean, k, r, n, gamma, kmin }
function sampleDegree(rng, D, kmax) {
  const m = Math.max(0, +D.mean || 0);
  let k;
  switch (D.dist) {
    case "fixed": k = Math.round(m); break;
    case "geometric": { const p = 1 / (1 + m); k = Math.floor(Math.log(1 - rng()) / Math.log(1 - p)); break; }
    case "negbin": { const r = Math.max(1e-3, +D.r || 1); k = poissonSample(rng, sampleGamma(rng, r, m / r)); break; }
    case "binomial": { const n = Math.max(1, Math.round(+D.n || Math.max(1, 2 * m))), p = Math.min(1, m / n); k = 0; for (let i = 0; i < n; i++) if (rng() < p) k++; break; }
    case "powerlaw": { const g = Math.max(2.01, +D.gamma || 2.5), k0 = Math.max(1, Math.round(+D.kmin || 2)); k = Math.floor(k0 * Math.pow(1 - rng(), -1 / (g - 1))); break; }
    default: k = poissonSample(rng, m);
  }
  return Math.max(0, Math.min(kmax, k));
}
// theoretical pmf for the histogram overlay
function degreePmf(D, kmax) {
  const m = Math.max(1e-9, +D.mean || 0), out = new Float64Array(kmax + 1);
  const lg = (x) => lgammaFn(x);
  for (let k = 0; k <= kmax; k++) {
    let p = 0;
    switch (D.dist) {
      case "fixed": p = k === Math.round(m) ? 1 : 0; break;
      case "geometric": { const q = 1 / (1 + m); p = q * Math.pow(1 - q, k); break; }
      case "negbin": { const r = Math.max(1e-3, +D.r || 1); p = Math.exp(lg(k + r) - lg(r) - lg(k + 1) + r * Math.log(r / (r + m)) + k * Math.log(m / (r + m))); break; }
      case "binomial": { const n = Math.max(1, Math.round(+D.n || Math.max(1, 2 * m))), q = Math.min(1, m / n); p = k > n ? 0 : Math.exp(lg(n + 1) - lg(k + 1) - lg(n - k + 1) + k * Math.log(q) + (n - k) * Math.log(1 - q + 1e-300)); break; }
      case "powerlaw": { const g = Math.max(2.01, +D.gamma || 2.5), k0 = Math.max(1, Math.round(+D.kmin || 2)); p = k < k0 ? 0 : Math.pow(k / k0, 1 - g) - Math.pow((k + 1) / k0, 1 - g); break; }
      default: p = Math.exp(-m + k * Math.log(m) - lg(k + 1));
    }
    out[k] = p;
  }
  return out;
}

// sc.contact.tau_scale multiplies every per-contact rate (1 = matched to the mean field)
// returns { n, adjStart, adj (undirected CSR), inStart, inAdj (who can infect i), directed, x, y, parent }
function buildNetwork(N, spec, seed) {
  const rng = makeRng((seed >>> 0) + 7919);
  const type = spec.type || "random";
  const D = Object.assign({ dist: "poisson", mean: 6 }, spec.degree || {});
  const kmax = Math.max(1, N - 1);
  const edges = new Map(); // key i*N+j (i<j)
  const E = [];
  const link = (i, j) => { if (i === j) return false; const a = Math.min(i, j), b = Math.max(i, j), key = a * N + b; if (edges.has(key)) return false; edges.set(key, E.length); E.push(a, b); return true; };
  let x = null, y = null, parent = null;
  const W = Math.ceil(Math.sqrt(N));
  if (type === "lattice") {
    const nb = spec.neighbourhood === 8 ? 8 : 4;
    for (let i = 0; i < N; i++) {
      const r = Math.floor(i / W), c = i % W;
      const cand = nb === 8 ? [[0, 1], [1, 0], [1, 1], [1, -1]] : [[0, 1], [1, 0]];
      for (const [dr, dc] of cand) { const rr = r + dr, cc = c + dc; if (rr >= 0 && cc >= 0 && cc < W) { const j = rr * W + cc; if (j < N) link(i, j); } }
    }
  } else if (type === "smallworld") {
    const k = Math.max(2, 2 * Math.round((+D.mean || 6) / 2)), p = Math.min(1, Math.max(0, spec.rewire == null ? 0.1 : +spec.rewire));
    for (let i = 0; i < N; i++) for (let s = 1; s <= k / 2; s++) {
      let j = (i + s) % N;
      if (rng() < p) { for (let tries = 0; tries < 50; tries++) { const c = Math.floor(rng() * N); if (c !== i && !edges.has(Math.min(i, c) * N + Math.max(i, c))) { j = c; break; } } }
      link(i, j);
    }
  } else if (type === "scalefree") {
    const m = Math.max(1, Math.round((+D.mean || 6) / 2)), rep = [];
    const m0 = Math.min(N, m + 1);
    for (let i = 0; i < m0; i++) for (let j = i + 1; j < m0; j++) { link(i, j); rep.push(i, j); }
    for (let i = m0; i < N; i++) {
      const chosen = new Set();
      while (chosen.size < Math.min(m, i)) chosen.add(rep.length ? rep[Math.floor(rng() * rep.length)] : Math.floor(rng() * i));
      for (const j of chosen) { link(i, j); rep.push(i, j); }
    }
  } else if (type === "tree") {
    // Galton-Watson tree in breadth-first order; extinct lineages restart a new root (forest)
    parent = new Int32Array(N).fill(-1);
    let next = 1, qh = 0; const queue = new Int32Array(N); queue[0] = 0; let qt = 1;
    while (next < N) {
      if (qh === qt) { queue[qt++] = next++; continue; }
      const a = queue[qh++];
      const kids = sampleDegree(rng, D, N);
      for (let c = 0; c < kids && next < N; c++) { parent[next] = a; link(a, next); queue[qt++] = next++; }
    }
  } else if (type === "spatial") {
    // positions on a jittered grid (so the agent field shows space); each node wants d_i contacts
    // and is joined to the nearest nodes that still have free contacts
    x = new Float64Array(N); y = new Float64Array(N);
    for (let i = 0; i < N; i++) { x[i] = (i % W) + 0.5 + (rng() - 0.5) * 0.8; y[i] = Math.floor(i / W) + 0.5 + (rng() - 0.5) * 0.8; }
    const want = new Int32Array(N); for (let i = 0; i < N; i++) want[i] = sampleDegree(rng, D, Math.min(kmax, 200));
    const order = new Int32Array(N); for (let i = 0; i < N; i++) order[i] = i;
    for (let i = N - 1; i > 0; i--) { const j = Math.floor(rng() * (i + 1)); const t = order[i]; order[i] = order[j]; order[j] = t; }
    const H = Math.ceil(N / W);
    for (const i of order) {
      if (want[i] <= 0) continue;
      const r0 = Math.floor(i / W), c0 = i % W;
      for (let R = 1; R <= 12 && want[i] > 0; R++) {
        const cand = [];
        for (let r = Math.max(0, r0 - R); r <= Math.min(H - 1, r0 + R); r++) for (let c = Math.max(0, c0 - R); c <= Math.min(W - 1, c0 + R); c++) {
          const j = r * W + c; if (j >= N || j === i || want[j] <= 0) continue;
          if (edges.has(Math.min(i, j) * N + Math.max(i, j))) continue;
          cand.push([(x[i] - x[j]) ** 2 + (y[i] - y[j]) ** 2, j]);
        }
        cand.sort((a, b) => a[0] - b[0]);
        for (const [, j] of cand) { if (want[i] <= 0) break; if (want[j] <= 0) continue; if (link(i, j)) { want[i]--; want[j]--; } }
      }
    }
  } else {
    // erased configuration model
    const deg = new Int32Array(N); let S = 0;
    for (let i = 0; i < N; i++) { deg[i] = sampleDegree(rng, D, kmax); S += deg[i]; }
    if (S % 2) { deg[Math.floor(rng() * N)]++; S++; }
    const stubs = new Int32Array(S); let p = 0;
    for (let i = 0; i < N; i++) for (let d = 0; d < deg[i]; d++) stubs[p++] = i;
    for (let i = S - 1; i > 0; i--) { const j = Math.floor(rng() * (i + 1)); const t = stubs[i]; stubs[i] = stubs[j]; stubs[j] = t; }
    for (let i = 0; i + 1 < S; i += 2) link(stubs[i], stubs[i + 1]);
  }
  // CSR adjacency (undirected) and "can be infected by" lists
  const nE = E.length / 2, degree = new Int32Array(N);
  for (let e = 0; e < nE; e++) { degree[E[2 * e]]++; degree[E[2 * e + 1]]++; }
  const adjStart = new Int32Array(N + 1); for (let i = 0; i < N; i++) adjStart[i + 1] = adjStart[i] + degree[i];
  const adj = new Int32Array(2 * nE), fill = adjStart.slice(0, N);
  for (let e = 0; e < nE; e++) { const a = E[2 * e], b = E[2 * e + 1]; adj[fill[a]++] = b; adj[fill[b]++] = a; }
  const directed = type === "tree" && !!spec.downstream_only;
  let inStart = adjStart, inAdj = adj, outStart = adjStart, outAdj = adj;
  if (directed) {
    inStart = new Int32Array(N + 1); inAdj = new Int32Array(N);
    let q = 0; for (let i = 0; i < N; i++) { inStart[i] = q; if (parent[i] >= 0) inAdj[q++] = parent[i]; } inStart[N] = q; inAdj = inAdj.slice(0, q);
    const kc = new Int32Array(N); for (let i = 0; i < N; i++) if (parent[i] >= 0) kc[parent[i]]++;
    outStart = new Int32Array(N + 1); for (let i = 0; i < N; i++) outStart[i + 1] = outStart[i] + kc[i];
    outAdj = new Int32Array(outStart[N]); const f2 = outStart.slice(0, N);
    for (let i = 0; i < N; i++) if (parent[i] >= 0) outAdj[f2[parent[i]]++] = i;
  }
  return { n: N, nE, type, degreeSpec: D, adjStart, adj, inStart, inAdj, outStart, outAdj, directed, degree, x, y, parent, W };
}

function networkStats(G, seed) {
  const N = G.n, deg = G.degree;
  let s1 = 0, s2 = 0, kmax = 0;
  for (let i = 0; i < N; i++) { s1 += deg[i]; s2 += deg[i] * deg[i]; if (deg[i] > kmax) kmax = deg[i]; }
  const mean = s1 / N, varK = s2 / N - mean * mean;
  const hist = new Array(kmax + 1).fill(0); for (let i = 0; i < N; i++) hist[deg[i]]++;
  // clustering coefficient on a sample of nodes
  const rng = makeRng((seed >>> 0) + 31);
  let tri = 0, wedges = 0;
  for (let s = 0; s < Math.min(N, 2000); s++) {
    const i = N <= 2000 ? s : Math.floor(rng() * N), a = G.adjStart[i], b = G.adjStart[i + 1], k = b - a;
    if (k < 2) continue;
    const nb = new Set(); for (let p = a; p < b; p++) nb.add(G.adj[p]);
    let t = 0; for (let p = a; p < b; p++) { const j = G.adj[p]; for (let q = G.adjStart[j]; q < G.adjStart[j + 1]; q++) if (nb.has(G.adj[q])) t++; }
    tri += t / 2; wedges += k * (k - 1) / 2;
  }
  // largest connected component
  const comp = new Int32Array(N).fill(-1), stack = new Int32Array(N); let best = 0, nc = 0;
  for (let i = 0; i < N; i++) {
    if (comp[i] >= 0) continue;
    let sp = 0, size = 0; stack[sp++] = i; comp[i] = nc;
    while (sp) { const u = stack[--sp]; size++; for (let p = G.adjStart[u]; p < G.adjStart[u + 1]; p++) { const v = G.adj[p]; if (comp[v] < 0) { comp[v] = nc; stack[sp++] = v; } } }
    if (size > best) best = size; nc++;
  }
  return { nodes: N, edges: G.nE, mean, var: varK, kmax, hist, clustering: wedges ? tri / wedges : 0, components: nc, giant: best,
    excess: mean > 0 ? (varK + mean * mean - mean) / mean : 0 };
}

// Fenwick tree for sampling nodes in proportion to their hazard
function makeFenwick(n) {
  const t = new Float64Array(n + 1), v = new Float64Array(n);
  let top = 1; while (top * 2 <= n) top *= 2;
  return {
    get total() { let s = 0, i = n; while (i > 0) { s += t[i]; i -= i & -i; } return s; },
    value: (i) => v[i],
    set(i, x) { const d = x - v[i]; if (d === 0) return; v[i] = x; for (let j = i + 1; j <= n; j += j & -j) t[j] += d; },
    // smallest index with prefix sum > u
    find(u) { let pos = 0; for (let step = top; step > 0; step >>= 1) { const nx = pos + step; if (nx <= n && t[nx] <= u) { pos = nx; u -= t[nx]; } } return Math.min(pos, n - 1); },
    rebuild() { t.fill(0); for (let i = 0; i < n; i++) { for (let j = i + 1; j <= n; j += j & -j) t[j] += v[i]; } },
  };
}

function isNetworkScenario(sc) { return !!(sc && sc.contact && sc.contact.type && sc.contact.type !== "homogeneous"); }
function validateNetwork(sc, M) {
  const errs = [];
  if (!isNetworkScenario(sc)) return errs;
  if (M.flows.some((f) => f.from < 0 || f.to < 0)) errs.push("Contact networks need a closed population: remove births, deaths and other entries or exits (or use homogeneous mixing).");
  const N = sc.population && sc.population.initial_size;
  if (N > 200000) errs.push("Contact networks are limited to 200,000 individuals.");
  const D = (sc.contact.degree || {});
  if (["random", "spatial", "tree", "smallworld", "scalefree"].includes(sc.contact.type) && !(+D.mean > 0)) errs.push("Mean number of contacts must be greater than 0.");
  if (sc.contact.type === "tree" && D.dist === "fixed" && Math.round(+D.mean) < 1) errs.push("A tree needs at least one offspring per individual.");
  return errs;
}

function createNetEngine(sc) {
  let M = buildModel(sc.model_text);
  applyOverrides(M, sc.param_overrides);
  M = withScale(M, sc.system_scale);
  const errs = validateScenario(sc, M).concat(validateNetwork(sc, M));
  if (errs.length) throw new Error(errs.join(" "));
  const names = M.compartments, C = names.length, flows = M.flows, F = flows.length;
  const P = M._p, evalDerived = M._evalDerived;
  const N = sc.population.initial_size;
  const rng = makeRng(sc.seed == null ? 1 : sc.seed);
  const netSeed = sc.contact.network_seed == null ? (sc.seed == null ? 1 : sc.seed) : sc.contact.network_seed;
  const G = buildNetwork(N, sc.contact, netSeed);
  const NS = networkStats(G, netSeed);
  const kbar = Math.max(1e-9, NS.mean);
  const tauScale = sc.contact.tau_scale == null ? 1 : Math.max(0, +sc.contact.tau_scale);
  const tMax = sc.stopping.t_max, stopNoInf = !!sc.stopping.stop_when_no_infected;
  const cumStop = sc.stopping.cumulative_infections > 0 ? sc.stopping.cumulative_infections : Infinity;
  const dtRec = sc.output_interval;
  const stopIdx = (sc.stop_compartments && sc.stop_compartments.length ? sc.stop_compartments.map((n) => names.indexOf(n)) : M.infectedDefault);
  const infIdx = M.infectious, isInf = new Uint8Array(C), isInfected = new Uint8Array(C);
  infIdx.forEach((c) => (isInf[c] = 1)); (stopIdx.length ? stopIdx : M.infectedDefault).forEach((c) => (isInfected[c] = 1)); infIdx.forEach((c) => (isInfected[c] = 1));
  const timeDep = M.timeDependent;
  const IV = normInterventions(sc.interventions, M);
  const pops = populationsOf(M);
  const tested = new Uint8Array(C); IV.isolation.tested.forEach((c) => (tested[c] = 1));
  const scopeSet = scopeOf(M, IV.isolation.tested), inScope = new Uint8Array(C); scopeSet.forEach((c) => (inScope[c] = 1));
  const vacPop = IV.vaccination.enabled ? pops.find((g) => g.includes(IV.vaccination.from)) : null;
  const warnings = [];

  // ---- initial state: seeds at random nodes, or in one connected cluster
  const state = new Uint8Array(N), members = names.map(() => new Int32Array(N)), cnt = new Int32Array(C), xs = new Float64Array(C), pos = new Int32Array(N);
  const iso = new Uint8Array(N), isoCnt = new Int32Array(C);
  function add(a, c) { state[a] = c; pos[a] = cnt[c]; members[c][cnt[c]++] = a; xs[c] = cnt[c]; if (iso[a]) { if (isInfected[c]) isoCnt[c]++; else iso[a] = 0; } }
  function remove(a) { const c = state[a], p = pos[a], arr = members[c], last = arr[cnt[c] - 1]; arr[p] = last; pos[last] = p; cnt[c]--; xs[c] = cnt[c]; if (iso[a]) isoCnt[c]--; }
  const order = new Int32Array(N); for (let i = 0; i < N; i++) order[i] = i;
  for (let i = N - 1; i > 0; i--) { const j = Math.floor(rng() * (i + 1)); const t = order[i]; order[i] = order[j]; order[j] = t; }
  // non-first compartments are seeded first so that clustered seeding puts infections together
  const seedOrder = [];
  if (sc.contact.seed_cluster) {
    const seen = new Uint8Array(N), q = []; let head = 0; const start = sc.contact.type === "tree" ? 0 : order[0];
    q.push(start); seen[start] = 1;
    while (head < q.length) { const u = q[head++]; seedOrder.push(u); for (let p = G.adjStart[u]; p < G.adjStart[u + 1]; p++) { const v = G.adj[p]; if (!seen[v]) { seen[v] = 1; q.push(v); } } }
    for (let i = 0; i < N; i++) if (!seen[order[i]]) seedOrder.push(order[i]);
  } else for (let i = 0; i < N; i++) seedOrder.push(order[i]);
  { let k = 0; for (let c = C - 1; c >= 0; c--) { const n0 = sc.initial[names[c]] || 0; for (let m = 0; m < n0; m++, k++) add(seedOrder[k], c); } }
  const x0 = Float64Array.from(xs);

  // ---- per-contact rates matched to the mean field
  const infFlows = []; // { j, from, to, a: Float64Array(C) per-contact rate at t = 0, base: r_f(x0, 0) }
  for (let j = 0; j < F; j++) {
    const f = flows[j]; if (f.kind !== "infection") continue;
    const X = Float64Array.from(x0); const xsrc = X[f.from]; if (xsrc < 1) X[f.from] = 1;
    const r = (Y) => f.fn(Y, P, evalDerived(Y, 0), 0);
    const r0 = r(X), a = new Float64Array(C);
    for (const c of f.infectors) {
      const k = f.comp[c];
      let d;
      if (k >= 0 && X[k] >= 1) { X[c] += 1; X[k] -= 1; d = r(X) - r0; X[c] -= 1; X[k] += 1; }
      else { X[c] += 1; d = r(X) - r0; X[c] -= 1; }
      a[c] = Math.max(0, d / X[f.from]) * N / kbar * tauScale;
      // nonlinearity check
      X[c] += 2; const d2 = r(X) - r0; X[c] -= 2;
      if (d > 0 && Math.abs(d2 - 2 * d) > 0.02 * Math.abs(2 * d)) warnings.push(`The rate ${f.text} is not linear in ${names[c]}; on the network it is linearised at the initial state.`);
    }
    const ref = Float64Array.from(x0); for (const c of f.infectors) if (ref[c] < 1) ref[c] = 1; if (ref[f.from] < 1) ref[f.from] = 1;
    infFlows.push({ j, from: f.from, to: f.to, a, base: f.fn(ref, P, evalDerived(ref, 0), 0), ref, f });
  }
  const IF = infFlows.length;
  const isoEff = IV.isolation.effectiveness;
  // S[q][i]: sum over i's possible infectors of a_q[state(j)] * (isolated ? 1 - eff : 1)
  const S = infFlows.map(() => new Float64Array(N));
  const fen = infFlows.map(() => makeFenwick(N));
  const wOf = (q, j) => infFlows[q].a[state[j]] * (iso[j] ? 1 - isoEff : 1);
  for (let q = 0; q < IF; q++) {
    for (let i = 0; i < N; i++) { let s = 0; for (let p = G.inStart[i]; p < G.inStart[i + 1]; p++) s += wOf(q, G.inAdj[p]); S[q][i] = s; }
    for (let i = 0; i < N; i++) fen[q].set(i, state[i] === infFlows[q].from ? S[q][i] : 0);
  }
  // node j changes weight (state or isolation): update everyone j can infect
  function changeWeight(j, oldW) {
    for (let q = 0; q < IF; q++) {
      const d = wOf(q, j) - oldW[q]; if (d === 0) continue;
      for (let p = G.outStart[j]; p < G.outStart[j + 1]; p++) { const i = G.outAdj[p]; S[q][i] += d; if (state[i] === infFlows[q].from) fen[q].set(i, Math.max(0, S[q][i])); }
    }
  }
  const oldWs = new Float64Array(Math.max(1, IF));
  function snapW(j) { for (let q = 0; q < IF; q++) oldWs[q] = wOf(q, j); return oldWs; }
  function moveNode(a, to) {
    const from = state[a], ow = Float64Array.from(snapW(a));
    remove(a); add(a, to);
    for (let q = 0; q < IF; q++) { if (infFlows[q].from === from) fen[q].set(a, 0); if (infFlows[q].from === to) fen[q].set(a, Math.max(0, S[q][a])); }
    changeWeight(a, ow);
  }

  // ---- genealogy and timing per individual
  const infectorOf = new Int32Array(N).fill(-1), tInf = new Float64Array(N).fill(NaN), tLeftInf = new Float64Array(N).fill(NaN), secondary = new Int32Array(N);
  // ---- event log
  const LOG_CAP = 5000000;
  let logN = 0, logCap = 1 << 16, logTruncated = false;
  let lt = new Float64Array(logCap), la = new Int32Array(logCap), lf = new Uint8Array(logCap), lto = new Uint8Array(logCap), lby = new Int32Array(logCap);
  function logEvent(t, a, f, to, by) {
    if (logN >= logCap) {
      if (logCap >= LOG_CAP) { logTruncated = true; return; }
      const nc = Math.min(logCap * 2, LOG_CAP), g = (A, T) => { const B = new T(nc); B.set(A); return B; };
      lt = g(lt, Float64Array); la = g(la, Int32Array); lf = g(lf, Uint8Array); lto = g(lto, Uint8Array); lby = g(lby, Int32Array); logCap = nc;
    }
    lt[logN] = t; la[logN] = a; lf[logN] = f; lto[logN] = to; lby[logN] = by; logN++;
  }
  const heap = makeHeap();
  const stats = { detected: 0, tracedFound: 0, tracedMissed: 0, tracedAlready: 0, tracedRecovered: 0, doses: 0, vaccinated: 0, lockdownOn: false, lockdownDays: 0, lockdownSince: 0 };
  if (IV.lockdown.enabled && IV.lockdown.mode === "time") { heap.push({ t: IV.lockdown.t_start, type: "switch" }); if (isFinite(IV.lockdown.t_end)) heap.push({ t: IV.lockdown.t_end, type: "switch" }); }
  if (IV.vaccination.enabled) { heap.push({ t: IV.vaccination.t_start, type: "switch" }); if (isFinite(IV.vaccination.t_end)) heap.push({ t: IV.vaccination.t_end, type: "switch" }); }
  const episode = new Int32Array(N);
  function scheduleDetection(a, tNow) {
    if (!IV.isolation.enabled || iso[a] || !tested[state[a]] || !(rng() < IV.isolation.detect_prob)) return;
    const d = IV.isolation.detect_delay > 0 ? -Math.log(1 - rng()) * IV.isolation.detect_delay : 0;
    heap.push({ t: tNow + d, type: "detect", a, ep: episode[a] });
  }
  for (let a = 0; a < N; a++) if (state[a] !== 0) { episode[a] = 1; logEvent(0, a, 0, state[a], BY.SEED); if (isInf[state[a]]) { tInf[a] = 0; scheduleDetection(a, 0); } }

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
    return false;
  }
  function lockdownActive(tt) { const L = IV.lockdown; if (!L.enabled) return false; return L.mode === "time" ? tt >= L.t_start && tt < L.t_end : stats.lockdownOn; }
  function updateThresholdLockdown(tt) {
    const L = IV.lockdown; if (!L.enabled || L.mode !== "threshold") return;
    const prev = sumOf(infIdx);
    if (!stats.lockdownOn && prev > L.on_above) { stats.lockdownOn = true; stats.lockdownSince = tt; logEvent(tt, -1, OUTSIDE, OUTSIDE, BY.LOCK_ON); }
    else if (stats.lockdownOn && prev < L.off_below) { stats.lockdownOn = false; stats.lockdownDays += tt - stats.lockdownSince; logEvent(tt, -1, OUTSIDE, OUTSIDE, BY.LOCK_OFF); }
  }
  updateThresholdLockdown(0); checkStops();

  const rates = new Float64Array(F), mult = new Float64Array(IF);
  let vacRate = 0;
  function computeRates(tt) {
    const d = evalDerived(xs, tt), lockMul = lockdownActive(tt) ? 1 - IV.lockdown.reduction : 1;
    let R = 0;
    for (let j = 0; j < F; j++) {
      const f = flows[j];
      if (f.kind === "infection") { rates[j] = 0; continue; }
      let r = cnt[f.from] === 0 ? 0 : f.fn(xs, P, d, tt);
      if (!(r > 0)) r = 0; rates[j] = r; R += r;
    }
    for (let q = 0; q < IF; q++) {
      const g = infFlows[q];
      const m = timeDep && g.base > 0 ? Math.max(0, g.f.fn(g.ref, P, evalDerived(g.ref, tt), tt) / g.base) : 1;
      mult[q] = m * lockMul;
      const r = mult[q] * fen[q].total; rates[g.j] = r > 0 ? r : 0; R += rates[g.j];
    }
    vacRate = 0;
    const V = IV.vaccination;
    if (V.enabled && tt >= V.t_start && tt < V.t_end && V.doses_per_day > 0) { const pool = V.target_susceptible_only ? cnt[V.from] : vacPop.reduce((s, c) => s + cnt[c], 0); if (pool > 0) vacRate = V.doses_per_day; }
    return R + vacRate;
  }
  function pickInfector(q, i) {
    let W = 0; for (let p = G.inStart[i]; p < G.inStart[i + 1]; p++) W += wOf(q, G.inAdj[p]);
    if (!(W > 0)) return -1;
    let u = rng() * W;
    for (let p = G.inStart[i]; p < G.inStart[i + 1]; p++) { const w = wOf(q, G.inAdj[p]); if (u < w) return G.inAdj[p]; u -= w; }
    return G.inAdj[G.inStart[i + 1] - 1];
  }
  function isolate(a, tt, code) { const ow = Float64Array.from(snapW(a)); iso[a] = 1; isoCnt[state[a]]++; changeWeight(a, ow); logEvent(tt, a, state[a], state[a], code); }
  // on a network, tracing follows the actual contacts of a detected case:
  // forward = all contacts (anyone the case may have infected), backward = the case's infector
  function traceFrom(a, tt) {
    const T = IV.tracing; if (!T.enabled) return;
    for (let p = G.adjStart[a]; p < G.adjStart[a + 1]; p++) {
      const b = G.adj[p];
      if (!(T.forward || (T.backward && infectorOf[a] === b))) continue;
      if (inScope[state[b]] && rng() < T.prob) heap.push({ t: tt + T.delay, type: "trace", a: b, ep: episode[b] });
    }
  }
  function processScheduled(ev, tt) {
    if (ev.type === "detect") {
      const a = ev.a;
      if (episode[a] === ev.ep && isInfected[state[a]] && !iso[a]) { isolate(a, tt, BY.DETECTED); stats.detected++; traceFrom(a, tt); }
    } else if (ev.type === "trace") {
      const a = ev.a;
      if (isInfected[state[a]] && inScope[state[a]] && !iso[a]) { isolate(a, tt, BY.TRACED); stats.tracedFound++; if (IV.tracing.recursive) traceFrom(a, tt); }
      else { stats.tracedMissed++; if (iso[a]) stats.tracedAlready++; else if (episode[a] > 0) stats.tracedRecovered++; }
    }
  }
  let piece = 0;
  const rateTime = (tt) => (timeDep ? piece * TIME_STEP : tt);
  function advance(tTarget, maxEv) {
    let ev = 0;
    while (!done && ev < maxEv && t < tTarget) {
      const R = computeRates(rateTime(t));
      const lim = Math.min(tTarget, tMax);
      const nextS = heap.size ? heap.peek().t : Infinity;
      if (R <= 1e-15) {
        const nb = Math.min(nextS, timeDep ? (piece + 1) * TIME_STEP : Infinity);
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
      if (nextS < tn && nextS <= lim) {
        pendingTn = -1; flushTo(nextS); t = Math.max(t, nextS);
        while (heap.size && heap.peek().t <= t) processScheduled(heap.pop(), t);
        updateThresholdLockdown(t); if (checkStops()) break; continue;
      }
      if (timeDep) { const nb = (piece + 1) * TIME_STEP; if (tn > nb && nb <= lim) { pendingTn = -1; flushTo(nb); t = nb; piece++; if (nb >= tMax) { finish("Reached the time limit"); break; } continue; } }
      if (tn > lim) { pendingTn = tn; flushTo(lim); t = lim; if (lim >= tMax) finish("Reached the time limit"); break; }
      pendingTn = -1; flushTo(tn); t = tn;
      let u = rng() * R;
      if (u >= R - vacRate) {
        const V = IV.vaccination; let a;
        if (V.target_susceptible_only) a = members[V.from][Math.floor(rng() * cnt[V.from])];
        else { const tot = vacPop.reduce((s, c) => s + cnt[c], 0); let v = Math.floor(rng() * tot), ci = 0; while (v >= cnt[vacPop[ci]]) { v -= cnt[vacPop[ci]]; ci++; } a = members[vacPop[ci]][v]; }
        stats.doses++;
        if (state[a] === V.from && rng() < V.efficacy) { moveNode(a, V.to); logEvent(t, a, V.from, V.to, BY.VACCINATION); stats.vaccinated++; }
        events++; ev++; if (checkStops()) break; continue;
      }
      let j = 0; while (j < F - 1 && u >= rates[j]) { u -= rates[j]; j++; }
      while (rates[j] === 0 && j > 0) j--;
      const f = flows[j];
      let a, by = BY.TRANSITION;
      if (f.kind === "infection") {
        const q = infFlows.findIndex((g) => g.j === j);
        const fw = fen[q]; a = fw.find(rng() * fw.total);
        if (state[a] !== f.from) { // round-off: fall back to a scan
          let best = -1; for (let i = 0; i < N; i++) if (state[i] === f.from && fw.value(i) > 0) { best = i; break; }
          if (best < 0) { fw.rebuild(); continue; } a = best;
        }
        by = pickInfector(q, a); inc++; cum++;
        if (by < 0) by = BY.INFECTION_UNKNOWN; else secondary[by]++;
        episode[a]++; infectorOf[a] = by >= 0 ? by : -1;
      } else a = members[f.from][Math.floor(rng() * cnt[f.from])];
      const wasInf = isInf[state[a]];
      moveNode(a, f.to);
      if (isInf[f.to] && !wasInf) { tInf[a] = t; tLeftInf[a] = NaN; scheduleDetection(a, t); }
      if (wasInf && !isInf[f.to]) tLeftInf[a] = t;
      if (iso[a] && !isInfected[f.to]) { const ow = Float64Array.from(snapW(a)); iso[a] = 0; changeWeight(a, ow); }
      logEvent(t, a, f.from, f.to, by);
      events++; ev++;
      const Ii = sumOf(infIdx); if (Ii > peakI) { peakI = Ii; peakT = t; }
      updateThresholdLockdown(t);
      if (checkStops()) break;
    }
    return ev;
  }

  const nm = (c) => (c === OUTSIDE ? "outside" : names[c]);
  const KIND = { [-1]: "transition", [-2]: "seed", [-3]: "vaccination", [-4]: "infection", [-10]: "detected_isolated", [-11]: "traced_isolated", [-12]: "lockdown_on", [-13]: "lockdown_off" };
  function kindOf(i) { if (lby[i] >= 0) return "infection"; if (lby[i] === -1) return "transition"; return KIND[lby[i]] || "event"; }
  function history(a) { const out = []; for (let i = 0; i < logN; i++) if (la[i] === a) out.push({ t: lt[i], from: nm(lf[i]), to: nm(lto[i]), by: lby[i], kind: kindOf(i) }); return out; }
  function seriesCSV() {
    const L = ["time," + names.join(",") + ",population,new_infections,cumulative_infections"];
    for (let i = 0; i < sT.length; i++) L.push(+sT[i].toFixed(6) + "," + sCounts[i].join(",") + "," + N + "," + sInc[i] + "," + sCum[i]);
    return L.join("\n") + "\n";
  }
  function eventCSV() {
    const L = ["time,agent,from,to,event,infector"];
    for (let i = 0; i < logN; i++) L.push(+lt[i].toFixed(6) + "," + (la[i] >= 0 ? la[i] : "") + "," + (lby[i] <= -12 ? "" : nm(lf[i])) + "," + (lby[i] <= -12 ? "" : nm(lto[i])) + "," + kindOf(i) + "," + (lby[i] >= 0 ? lby[i] : ""));
    return L.join("\n") + "\n";
  }
  function edgeCSV() { const L = ["source,target"]; for (let i = 0; i < N; i++) for (let p = G.adjStart[i]; p < G.adjStart[i + 1]; p++) if (G.adj[p] > i) L.push(i + "," + G.adj[p]); return L.join("\n") + "\n"; }
  function hit(i, kind, c) {
    if (kind === "infection") return lby[i] >= 0 || lby[i] === BY.INFECTION_UNKNOWN;
    if (kind === "detected") return lby[i] === BY.DETECTED || lby[i] === BY.TRACED;
    return c >= 0 && lto[i] === c && lf[i] !== c && lby[i] > -10;
  }
  function dailyEvents(kind, T) {
    const D = Math.ceil(T), out = new Float64Array(D), c = kind.startsWith("enter:") ? names.indexOf(kind.slice(6)) : -1;
    for (let i = 0; i < logN; i++) { const tt = lt[i]; if (tt <= 0 || tt > T) continue; if (hit(i, kind, c)) out[Math.min(D - 1, Math.ceil(tt) - 1)]++; }
    return out;
  }
  function observe(obs) {
    const r = makeRng((obs.seed == null ? 7 : obs.seed) + 104729);
    const iv = Math.max(1, Math.round(obs.interval || 1)), tEnd = t, nb = Math.max(1, Math.floor(tEnd / iv + 1e-9));
    const truth = new Array(nb).fill(0), observed = new Array(nb).fill(0), kind = obs.event || "infection";
    const c = kind.startsWith("enter:") ? names.indexOf(kind.slice(6)) : -1, p = obs.p_report == null ? 1 : obs.p_report;
    const lineList = [];
    for (let i = 0; i < logN; i++) {
      const tt = lt[i]; if (tt <= 0 || !hit(i, kind, c)) continue;
      const bt = Math.floor((tt - 1e-12) / iv); if (bt < nb) truth[bt]++;
      if (!(r() < p)) continue;
      const rt = tt + sampleDelay(r, obs.delay_mean, obs.delay_sd); if (rt > tEnd) continue;
      const br = Math.floor((rt - 1e-12) / iv); if (br < nb) observed[br]++;
      if (lineList.length < 200000) lineList.push([la[i], +tt.toFixed(4), +rt.toFixed(4)]);
    }
    return { t: truth.map((_, k) => (k + 1) * iv), truth, observed, interval: iv, tEnd, kind, lineList };
  }
  function viewState() { const v = state.slice(); for (let a = 0; a < N; a++) if (iso[a]) v[a] |= ISO_FLAG; return v; }
  function agentInfo(a) {
    const nbStates = new Array(C).fill(0);
    for (let p = G.adjStart[a]; p < G.adjStart[a + 1]; p++) nbStates[state[G.adj[p]]]++;
    return { a, state: names[state[a]], degree: G.adjStart[a + 1] - G.adjStart[a], neighbours: nbStates, infector: infectorOf[a], tInfectious: tInf[a], tLeftInfectious: tLeftInf[a], secondary: secondary[a], isolated: !!iso[a], parent: G.parent ? G.parent[a] : -1 };
  }
  // ego network: the agent, its contacts and (some of) their contacts
  function ego(a, cap2 = 80) {
    const n1 = [], seen = new Set([a]);
    for (let p = G.adjStart[a]; p < G.adjStart[a + 1] && n1.length < 60; p++) { const b = G.adj[p]; seen.add(b); n1.push(b); }
    const n2 = [];
    for (const b of n1) for (let p = G.adjStart[b]; p < G.adjStart[b + 1] && n2.length < cap2; p++) { const c = G.adj[p]; if (!seen.has(c)) { seen.add(c); n2.push([c, b]); } }
    const s1 = new Set(n1), links = [];
    for (const b of n1) for (let p = G.adjStart[b]; p < G.adjStart[b + 1]; p++) { const c = G.adj[p]; if (c > b && s1.has(c)) links.push([b, c]); }
    const st = (i) => state[i] | (iso[i] ? ISO_FLAG : 0);
    return { a, sa: st(a), n1: n1.map((b) => [b, st(b), infectorOf[b] === a ? 1 : infectorOf[a] === b ? 2 : 0]), n2: n2.map(([c, b]) => [c, st(c), b, infectorOf[c] === b ? 1 : 0]), links, degree: G.adjStart[a + 1] - G.adjStart[a] };
  }
  const tauList = infFlows.map((g) => ({ flow: `${names[g.from]} -> ${names[g.to]}`, rates: g.f.infectors.map((c) => ({ comp: names[c], tau: g.a[c] })) }));
  const netInfo = Object.assign({ type: G.type, directed: G.directed, tau: tauList, warnings: [...new Set(warnings)], pmf: Array.from(degreePmf(G.degreeSpec, NS.kmax)) }, NS);
  return {
    advance, history, seriesCSV, eventCSV, edgeCSV, dailyEvents, observe, viewState, agentInfo, ego, netInfo, state, names, model: M, network: G,
    get t() { return t; }, get done() { return done; }, get reason() { return reason; },
    get counts() { return Array.from(cnt); }, get cum() { return cum; }, get events() { return events; },
    get peak() { return { n: peakI, t: peakT }; }, get logTruncated() { return logTruncated; },
    get stats() { let isoNow = 0; for (let c = 0; c < C; c++) isoNow += isoCnt[c]; return Object.assign({}, stats, { isolatedNow: isoNow, lockdownDays: IV.lockdown.enabled && IV.lockdown.mode === "time" ? Math.max(0, Math.min(t, IV.lockdown.t_end) - IV.lockdown.t_start) : stats.lockdownDays + (stats.lockdownOn ? t - stats.lockdownSince : 0), lockdownActive: lockdownActive(t) }); },
    series: { t: sT, counts: sCounts, inc: sInc, cum: sCum },
  };
}
// one entry point for both contact structures
function makeEngine(sc) { return isNetworkScenario(sc) ? createNetEngine(sc) : createEngine(sc); }

// ---------------------------------------------------------------------------
// Deterministic reference for networks: the pairwise model (Keeling 1999; Rand 1999),
// written for any compartmental model. State: node counts [A] and ordered pair counts
// [AB] (edges with one end in A and the other in B). Per-capita flows move nodes and
// both kinds of pair ends; infection of an S node in a pair (S,Y) comes from Y itself and
// from the node's other neighbours through the triple closure
//   [cSY] = Q [cS][SY]/[S] * ((1 - phi) + phi N/<k> [cY]/([c][Y])),
//   Q = (<k^2> - <k>)/<k>^2 (= (n-1)/n on regular networks), phi = clustering.
// On trees with transmission only from parent to child the pairs are directed.
// ---------------------------------------------------------------------------
function perContactRates(M, x0, N, kbar, tauScale) {
  const P = M._p, evalDerived = M._evalDerived, out = [];
  M.flows.forEach((f, j) => {
    if (f.kind !== "infection") return;
    const X = Float64Array.from(x0); if (X[f.from] < 1) X[f.from] = 1;
    const r = (Y) => f.fn(Y, P, evalDerived(Y, 0), 0), r0 = r(X), a = new Float64Array(M.compartments.length);
    for (const c of f.infectors) {
      const k = f.comp[c]; let d;
      if (k >= 0 && X[k] >= 1) { X[c] += 1; X[k] -= 1; d = r(X) - r0; X[c] -= 1; X[k] += 1; } else { X[c] += 1; d = r(X) - r0; X[c] -= 1; }
      a[c] = Math.max(0, d / X[f.from]) * N / kbar * tauScale;
    }
    const ref = Float64Array.from(x0); for (const c of f.infectors) if (ref[c] < 1) ref[c] = 1; if (ref[f.from] < 1) ref[f.from] = 1;
    out.push({ j, from: f.from, to: f.to, a, base: f.fn(ref, P, evalDerived(ref, 0), 0), ref, f });
  });
  return out;
}
function solvePairwise(sc, M, stats) {
  M = withScale(M, sc.system_scale);
  const C = M.compartments.length, N = sc.population.initial_size, flows = M.flows, P = M._p, evalDerived = M._evalDerived;
  const directed = !!stats.directed, kbar = Math.max(1e-9, stats.mean);
  const Q = directed ? 1 : Math.max(0, (stats.var + stats.mean * stats.mean - stats.mean) / (stats.mean * stats.mean));
  const phi = directed ? 0 : Math.min(0.99, Math.max(0, stats.clustering || 0));
  const E = stats.edges, tauScale = sc.contact.tau_scale == null ? 1 : +sc.contact.tau_scale;
  const x0 = Float64Array.from(M.compartments.map((c) => sc.initial[c] || 0));
  const IF = perContactRates(M, x0, N, kbar, tauScale);
  const IV = normInterventions(sc.interventions, M), timeDep = M.timeDependent;
  const lockOn = (t) => IV.lockdown.enabled && IV.lockdown.mode === "time" && t >= IV.lockdown.t_start && t < IV.lockdown.t_end;
  // y = [X (C), pairs (C*C)]
  const D = C + C * C, y = new Float64Array(D);
  for (let c = 0; c < C; c++) y[c] = x0[c];
  const pairsTotal = directed ? E : 2 * E;
  for (let a = 0; a < C; a++) for (let b = 0; b < C; b++) y[C + a * C + b] = pairsTotal * (x0[a] / N) * (x0[b] / N);
  const deriv = (t, y, dy) => {
    dy.fill(0);
    const X = y.subarray(0, C), Pr = (a, b) => y[C + a * C + b];
    const d = evalDerived(X, t);
    // per-capita flows (and vaccination)
    const moves = [];
    for (const f of flows) {
      if (f.kind === "infection" || f.from < 0 || f.to < 0 || X[f.from] <= 1e-12) continue;
      const r = f.fn(X, P, d, t); if (r > 0) moves.push([f.from, f.to, r / X[f.from]]);
    }
    const V = IV.vaccination;
    if (V.enabled && t >= V.t_start && t < V.t_end && V.doses_per_day > 0 && X[V.from] > 1e-9) {
      const pool = V.target_susceptible_only ? X[V.from] : (populationsOf(M).find((g) => g.includes(V.from)) || []).reduce((s, c) => s + X[c], 0);
      moves.push([V.from, V.to, Math.min(V.doses_per_day / Math.max(pool, 1e-9), 50) * V.efficacy]);
    }
    for (const [A, B, rho] of moves) {
      dy[A] -= rho * X[A]; dy[B] += rho * X[A];
      for (let Y = 0; Y < C; Y++) {
        const p1 = rho * Pr(A, Y); dy[C + A * C + Y] -= p1; dy[C + B * C + Y] += p1;    // first end moves
        if (!directed || true) { const p2 = rho * Pr(Y, A); dy[C + Y * C + A] -= p2; dy[C + Y * C + B] += p2; } // second end moves
      }
    }
    const lock = lockOn(t) ? 1 - IV.lockdown.reduction : 1;
    for (const g of IF) {
      const m = (timeDep && g.base > 0 ? Math.max(0, g.f.fn(g.ref, P, evalDerived(g.ref, t), t) / g.base) : 1) * lock;
      const S = g.from, T = g.to, XS = Math.max(X[S], 1e-12);
      // node infections: S nodes with infectious neighbours (undirected) or an infectious parent (directed)
      let rate = 0; for (let c = 0; c < C; c++) if (g.a[c]) rate += g.a[c] * (directed ? Pr(c, S) : Pr(S, c));
      rate *= m; dy[S] -= rate; dy[T] += rate;
      // hazard on an S node from its other neighbours (or, directed, from its own parent)
      if (directed) {
        // pair (S parent, Y child): the parent is infected by the grandparent
        let hz = 0; for (let c = 0; c < C; c++) if (g.a[c]) hz += g.a[c] * Pr(c, S); hz = m * hz / XS;
        for (let Y = 0; Y < C; Y++) { const v = hz * Pr(S, Y); dy[C + S * C + Y] -= v; dy[C + T * C + Y] += v; }
        // pair (Z parent, S child): the child is infected by its parent Z
        for (let Z = 0; Z < C; Z++) { const v = m * g.a[Z] * Pr(Z, S); if (v) { dy[C + Z * C + S] -= v; dy[C + Z * C + T] += v; } }
      } else {
        for (let Y = 0; Y < C; Y++) {
          const pSY = Pr(S, Y); if (pSY <= 0) continue;
          let h = g.a[Y];  // the partner itself
          for (let c = 0; c < C; c++) if (g.a[c]) {
            const cl = (1 - phi) + (phi > 0 && X[c] > 1e-9 && X[Y] > 1e-9 ? phi * (N / kbar) * Pr(c, Y) / (X[c] * X[Y]) : 0);
            h += g.a[c] * Q * Pr(c, S) / XS * cl;
          }
          const v = m * h * pSY;
          dy[C + S * C + Y] -= v; dy[C + T * C + Y] += v;   // S is the first end
          dy[C + Y * C + S] -= v; dy[C + Y * C + T] += v;   // and the second end of the reverse pair
        }
      }
    }
  };
  const T = sc.stopping.t_max, dtOut = sc.output_interval, K = Math.floor(T / dtOut + 1e-9);
  let maxRate = 0; for (const g of IF) for (let c = 0; c < C; c++) maxRate = Math.max(maxRate, g.a[c] * Math.max(1, stats.kmax || kbar));
  const h = Math.min(dtOut, 0.1, 0.25 / Math.max(1e-9, maxRate + 1));
  const k1 = new Float64Array(D), k2 = new Float64Array(D), k3 = new Float64Array(D), k4 = new Float64Array(D), tmp = new Float64Array(D);
  const out = { t: [0], x: [Array.from(y.subarray(0, C))], inc: [0] };
  let t = 0, cumPrev = 0, cumInf = 0;
  const infRate = (yy) => { let r = 0; for (const g of IF) for (let c = 0; c < C; c++) if (g.a[c]) r += g.a[c] * (directed ? yy[C + c * C + g.from] : yy[C + g.from * C + c]); return r; };
  for (let k = 1; k <= K; k++) {
    const tEnd = k * dtOut;
    while (t < tEnd - 1e-12) {
      const hh = Math.min(h, tEnd - t);
      deriv(t, y, k1); for (let i = 0; i < D; i++) tmp[i] = y[i] + 0.5 * hh * k1[i];
      deriv(t + hh / 2, tmp, k2); for (let i = 0; i < D; i++) tmp[i] = y[i] + 0.5 * hh * k2[i];
      deriv(t + hh / 2, tmp, k3); for (let i = 0; i < D; i++) tmp[i] = y[i] + hh * k3[i];
      deriv(t + hh, tmp, k4);
      const r1 = infRate(y), r4 = infRate(tmp);
      for (let i = 0; i < D; i++) { y[i] += hh / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]); if (y[i] < 0) y[i] = 0; }
      cumInf += hh * 0.5 * (r1 + r4) * (lockOn(t) ? 1 - IV.lockdown.reduction : 1);
      t += hh;
    }
    out.t.push(tEnd); out.x.push(Array.from(y.subarray(0, C))); out.inc.push(cumInf - cumPrev); cumPrev = cumInf;
  }
  return out;
}

// ---------------------------------------------------------------------------
// Edge-based compartmental model (Miller and Volz 2011, Miller, Slim and Volz 2012),
// generalised to any progression after infection. Exact in the large-population limit on
// configuration-model networks for models with one susceptible compartment, no return to
// it, and no births or deaths. theta: probability that an edge has not transmitted;
// phi_c: probability that it has not transmitted and the partner is in c.
//   theta' = -sum_c a_c phi_c,  S = s0 psi(theta),  phi_S = s0 psi'(theta)/<k>,
// partners leave S into the targets of the infection flows and then follow the per-capita
// transitions, losing phi at rate a_c while infectious.
// ---------------------------------------------------------------------------
function ebcmEligible(sc, M) {
  const inf = M.flows.filter((f) => f.kind === "infection");
  if (!inf.length) return false;
  const S = inf[0].from;
  if (inf.some((f) => f.from !== S)) return false;
  if (M.flows.some((f) => f.to === S || f.from < 0 || f.to < 0)) return false;
  const iv = sc.interventions || {};
  if ((iv.vaccination && iv.vaccination.enabled) || (iv.isolation && iv.isolation.enabled) || (iv.tracing && iv.tracing.enabled)) return false;
  return true;
}
function solveEBCM(sc, M, stats) {
  M = withScale(M, sc.system_scale);
  const C = M.compartments.length, N = sc.population.initial_size, P = M._p, evalDerived = M._evalDerived;
  const kbar = Math.max(1e-9, stats.mean), hist = stats.hist, pk = hist.map((n) => n / N), K = pk.length;
  const psi = (x, d) => { let s = 0; for (let k = d; k < K; k++) { if (!pk[k]) continue; let c = 1; for (let j = 0; j < d; j++) c *= k - j; s += pk[k] * c * Math.pow(x, k - d); } return s; };
  const tauScale = sc.contact.tau_scale == null ? 1 : +sc.contact.tau_scale;
  const x0 = Float64Array.from(M.compartments.map((c) => sc.initial[c] || 0));
  const IF = perContactRates(M, x0, N, kbar, tauScale), S = IF[0].from;
  const a = new Float64Array(C); for (const g of IF) for (let c = 0; c < C; c++) a[c] += g.a[c];
  const IV = normInterventions(sc.interventions, M), timeDep = M.timeDependent;
  const lockOn = (t) => IV.lockdown.enabled && IV.lockdown.mode === "time" && t >= IV.lockdown.t_start && t < IV.lockdown.t_end;
  const s0 = x0[S] / N;
  // y = [theta, phi_c (C), x_c (C) as fractions]
  const D = 1 + 2 * C, y = new Float64Array(D);
  y[0] = 1; for (let c = 0; c < C; c++) if (c !== S) { y[1 + c] = x0[c] / N; y[1 + C + c] = x0[c] / N; }
  y[1 + C + S] = s0;
  const mult = (g, t) => (timeDep && g.base > 0 ? Math.max(0, g.f.fn(g.ref, P, evalDerived(g.ref, t), t) / g.base) : 1) * (lockOn(t) ? 1 - IV.lockdown.reduction : 1);
  const deriv = (t, y, dy) => {
    dy.fill(0);
    const th = Math.min(1, Math.max(0, y[0])), phi = y.subarray(1, 1 + C), x = y.subarray(1 + C);
    // edge transmission by flow
    const shares = IF.map((g) => { const m = mult(g, t); let r = 0; for (let c = 0; c < C; c++) r += m * g.a[c] * phi[c]; return r; });
    const tot = shares.reduce((p, q) => p + q, 0);
    dy[0] = -tot;
    // partners leaving S (phi_S = s0 psi'(theta)/<k>) and nodes leaving S (S = s0 psi(theta))
    const dPhiS = s0 * psi(th, 2) / kbar * dy[0], dS = s0 * psi(th, 1) * dy[0];
    IF.forEach((g, q) => { const w = tot > 0 ? shares[q] / tot : 1 / IF.length; dy[1 + g.to] += -dPhiS * w; dy[1 + C + g.to] += -dS * w; });
    dy[1 + C + S] += dS;
    for (let c = 0; c < C; c++) if (c !== S) { let tc = 0; for (const g of IF) tc += mult(g, t) * g.a[c]; dy[1 + c] -= tc * phi[c]; }
    // per-capita progression (rates from node counts)
    const X = Float64Array.from(x, (v) => v * N), d = evalDerived(X, t);
    for (const f of M.flows) {
      if (f.kind === "infection" || X[f.from] <= 1e-12) continue;
      const r = f.fn(X, P, d, t); if (!(r > 0)) continue;
      const rho = r / X[f.from];
      dy[1 + C + f.from] -= rho * x[f.from]; dy[1 + C + f.to] += rho * x[f.from];
      dy[1 + f.from] -= rho * phi[f.from]; dy[1 + f.to] += rho * phi[f.from];
    }
  };
  const T = sc.stopping.t_max, dtOut = sc.output_interval, Kout = Math.floor(T / dtOut + 1e-9);
  let amax = 0; for (let c = 0; c < C; c++) amax = Math.max(amax, a[c]);
  const h = Math.min(dtOut, 0.05, 0.25 / Math.max(1e-9, amax * Math.max(1, stats.kmax || kbar)));
  const k1 = new Float64Array(D), k2 = new Float64Array(D), k3 = new Float64Array(D), k4 = new Float64Array(D), tmp = new Float64Array(D);
  const toX = () => Array.from(y.subarray(1 + C), (v) => v * N);
  const out = { t: [0], x: [toX()], inc: [0], method: "ebcm" };
  let t = 0, Sprev = y[1 + C + S];
  for (let k = 1; k <= Kout; k++) {
    const tEnd = k * dtOut;
    while (t < tEnd - 1e-12) {
      const hh = Math.min(h, tEnd - t);
      deriv(t, y, k1); for (let i = 0; i < D; i++) tmp[i] = y[i] + 0.5 * hh * k1[i];
      deriv(t + hh / 2, tmp, k2); for (let i = 0; i < D; i++) tmp[i] = y[i] + 0.5 * hh * k2[i];
      deriv(t + hh / 2, tmp, k3); for (let i = 0; i < D; i++) tmp[i] = y[i] + hh * k3[i];
      deriv(t + hh, tmp, k4);
      for (let i = 0; i < D; i++) { y[i] += hh / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]); if (i > 0 && y[i] < 0) y[i] = 0; }
      t += hh;
    }
    const Snow = y[1 + C + S];
    out.t.push(tEnd); out.x.push(toX()); out.inc.push(Math.max(0, (Sprev - Snow) * N)); Sprev = Snow;
  }
  return out;
}
