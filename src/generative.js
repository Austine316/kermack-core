// ---------------------------------------------------------------------------
// Generative models: a score-based (denoising diffusion) model of epidemic curves,
// trained offline (genmodel/train.py) and sampled here in the browser.
// The arithmetic repeats the training code exactly: epsilon-prediction MLP with
// sinusoidal time embedding, group embedding and residual blocks; DDIM sampling
// (eta = 0 deterministic, eta = 1 stochastic) on the cosine variance-preserving schedule.
// ---------------------------------------------------------------------------

function f16ToF32(u16) {
  const out = new Float32Array(u16.length);
  for (let i = 0; i < u16.length; i++) {
    const h = u16[i], s = h & 0x8000 ? -1 : 1, e = (h >> 10) & 0x1f, f = h & 0x3ff;
    out[i] = e === 0 ? s * Math.pow(2, -14) * (f / 1024) : e === 31 ? (f ? NaN : s * Infinity) : s * Math.pow(2, e - 15) * (1 + f / 1024);
  }
  return out;
}
function b64Bytes(b64) {
  if (typeof atob === "function") { const s = atob(b64), u = new Uint8Array(s.length); for (let i = 0; i < s.length; i++) u[i] = s.charCodeAt(i); return u; }
  return new Uint8Array(Buffer.from(b64, "base64"));
}
const b64U16 = (b64) => { const b = b64Bytes(b64); return new Uint16Array(b.buffer, b.byteOffset, b.byteLength / 2); };

function loadDiffusionModel(J) {
  const P = {};
  for (const [k, v] of Object.entries(J.params)) P[k] = { shape: v.shape, w: f16ToF32(b64U16(v.data)) };
  const decodeSet = (S) => { const u = b64U16(S.y), L = J.L, rows = []; for (let i = 0; i < S.n; i++) rows.push(Float64Array.from(u.subarray(i * L, (i + 1) * L), (v) => v / 1000)); return { y: rows, g: S.g, meta: S.meta }; };
  return { J, P, L: J.L, H: J.H, E: J.E, NB: J.NB, T: J.T, mu: J.mu, sd: J.sd, abar: J.abar, freqs: J.freqs, test: decodeSet(J.test), train: decodeSet(J.train) };
}

// y (n x out) = x (n x in) W (in x out) + b
function matmul(x, n, din, W, dout, b) {
  const y = new Float32Array(n * dout);
  for (let i = 0; i < n; i++) {
    const yo = i * dout, xo = i * din;
    if (b) for (let j = 0; j < dout; j++) y[yo + j] = b[j];
    for (let k = 0; k < din; k++) { const xv = x[xo + k]; if (xv === 0) continue; const wo = k * dout; for (let j = 0; j < dout; j++) y[yo + j] += xv * W[wo + j]; }
  }
  return y;
}
const siluInPlace = (a) => { for (let i = 0; i < a.length; i++) { const v = a[i]; a[i] = v / (1 + Math.exp(-v)); } return a; };
const siluCopy = (a) => siluInPlace(Float32Array.from(a));

function denoise(Mdl, x, n, t, g) {
  const { P, L, H, E, NB, T, freqs } = Mdl;
  // time embedding (same t for the whole batch)
  const te = new Float32Array(E);
  for (let i = 0; i < E / 2; i++) { const a = (t / T * 1000) * freqs[i]; te[i] = Math.sin(a); te[i + E / 2] = Math.cos(a); }
  const tv = matmul(siluInPlace(matmul(te, 1, E, P.Wt1.w, H, P.bt1.w)), 1, H, P.Wt2.w, H, P.bt2.w);
  const h = matmul(x, n, L, P.Win.w, H, P.bin.w);
  for (let i = 0; i < n; i++) { const go = g * H, o = i * H; for (let j = 0; j < H; j++) h[o + j] += tv[j] + P.G.w[go + j]; }
  for (let b = 0; b < NB; b++) {
    const u = matmul(siluCopy(h), n, H, P[`W${b}a`].w, H, P[`b${b}a`].w);
    const v = matmul(siluInPlace(u), n, H, P[`W${b}b`].w, H, P[`b${b}b`].w);
    for (let i = 0; i < h.length; i++) h[i] += v[i];
  }
  return matmul(siluInPlace(h), n, H, P.Wout.w, L, P.bout.w);
}

// async generator: yields progress, returns n samples of y = log(1 + daily cases)
async function* sampleDiffusion(Mdl, n, g, opts = {}) {
  const steps = opts.steps || 50, eta = opts.eta || 0, rng = makeRng(opts.seed == null ? 1 : opts.seed);
  const { L, T, abar, mu, sd } = Mdl;
  const LO = (0 - mu) / sd - 0.3, HI = (Math.log1p(3e6) - mu) / sd;
  const ts = [...new Set(Array.from({ length: steps }, (_, i) => Math.round(T - (T - 1) * i / Math.max(1, steps - 1))))];
  let x = new Float32Array(n * L); for (let i = 0; i < x.length; i++) x[i] = gaussian(rng);
  for (let s = 0; s < ts.length; s++) {
    const t = ts[s], a = abar[t - 1], ap = s + 1 < ts.length ? abar[ts[s + 1] - 1] : 1;
    const e = denoise(Mdl, x, n, t, g);
    const sig = eta > 0 && ap < 1 ? eta * Math.sqrt((1 - ap) / (1 - a) * (1 - a / ap)) : 0;
    const c = Math.sqrt(Math.max(0, 1 - ap - sig * sig));
    for (let i = 0; i < x.length; i++) {
      let x0 = (x[i] - Math.sqrt(1 - a) * e[i]) / Math.sqrt(a);
      x0 = Math.min(HI, Math.max(LO, x0));
      const ei = (x[i] - Math.sqrt(a) * x0) / Math.sqrt(1 - a);
      x[i] = Math.sqrt(ap) * x0 + c * ei + (sig > 0 ? sig * gaussian(rng) : 0);
    }
    yield { step: s + 1, of: ts.length };
  }
  const out = [];
  for (let i = 0; i < n; i++) out.push(Float64Array.from(x.subarray(i * L, (i + 1) * L), (v) => v * sd + mu));
  return out;
}

// ---- statistics shared with genmodel/export_eval.py
function curveStats(Y, gi) {
  const L = Y[0].length, k = (gi.mean / gi.sd) ** 2, th = gi.sd * gi.sd / gi.mean;
  const S = { level: [], peak_day: [], range: [], growth_rate: [], R_from_growth: [], growth_sd: [], acf7: [] };
  const n21 = Math.min(21, L), tm = (n21 - 1) / 2; let stt = 0; for (let t = 0; t < n21; t++) stt += (t - tm) ** 2;
  for (const y of Y) {
    let s = 0, mx = -Infinity, mn = Infinity, am = 0;
    for (let t = 0; t < L; t++) { s += y[t]; if (y[t] > mx) { mx = y[t]; am = t; } if (y[t] < mn) mn = y[t]; }
    S.level.push(s / L); S.peak_day.push(am); S.range.push(mx - mn);
    let ym = 0; for (let t = 0; t < n21; t++) ym += y[t] / n21;
    let sxy = 0; for (let t = 0; t < n21; t++) sxy += (y[t] - ym) * (t - tm);
    const r = sxy / stt; S.growth_rate.push(r); S.R_from_growth.push(Math.pow(Math.max(1e-6, 1 + r * th), k));
    const g = []; for (let t = 1; t < L; t++) g.push(y[t] - y[t - 1]);
    const gm = g.reduce((a, b) => a + b, 0) / g.length; let v = 0; for (const x of g) v += (x - gm) ** 2;
    S.growth_sd.push(Math.sqrt(v / g.length));
    let c7 = 0; for (let t = 7; t < g.length; t++) c7 += (g[t] - gm) * (g[t - 7] - gm);
    S.acf7.push(v > 1e-12 ? c7 / v : 0);
  }
  return S;
}
const STAT_LABELS = {
  level: "Mean level, log(1 + cases)", peak_day: "Day of the peak in the window", range: "Range, log scale",
  growth_rate: "Growth rate r over the first 21 days (per day)", R_from_growth: "Reproduction number from r", growth_sd: "Variability of daily growth", acf7: "Weekly autocorrelation of growth",
};
function ksStat(a, b) {
  const A = Float64Array.from(a).sort(), B = Float64Array.from(b).sort();
  let i = 0, j = 0, d = 0;
  while (i < A.length && j < B.length) { const x = Math.min(A[i], B[j]); while (i < A.length && A[i] <= x) i++; while (j < B.length && B[j] <= x) j++; d = Math.max(d, Math.abs(i / A.length - j / B.length)); }
  return d;
}
// asymptotic two-sample KS p-value
function ksPValue(D, n, m) {
  const en = Math.sqrt(n * m / (n + m)), lam = (en + 0.12 + 0.11 / en) * D;
  let s = 0; for (let k = 1; k <= 100; k++) s += 2 * (k % 2 ? 1 : -1) * Math.exp(-2 * k * k * lam * lam);
  return Math.min(1, Math.max(0, s));
}
function nearestRmse(A, B) {
  return A.map((a) => { let best = Infinity; for (const b of B) { let s = 0; for (let t = 0; t < a.length; t++) { const d = a[t] - b[t]; s += d * d; if (s > best * a.length) break; } best = Math.min(best, s / a.length); } return Math.sqrt(best); });
}
function quantileOf(arr, q) { const s = Float64Array.from(arr).sort(), i = (s.length - 1) * q, lo = Math.floor(i), hi = Math.ceil(i); return s[lo] + (s[hi] - s[lo]) * (i - lo); }
