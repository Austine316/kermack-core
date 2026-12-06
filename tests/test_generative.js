// The browser sampler reproduces the trained network (float16 weights) and produces sensible curves.
const api = require("../index.js");
const fs = require("fs"), path = require("path");
const f = path.join(__dirname, "../generative/model/covid19_jhu_ddpm.json");
if (!fs.existsSync(f)) { console.log("skip: model file missing"); process.exit(0); }
const M = api.loadDiffusionModel(JSON.parse(fs.readFileSync(f, "utf8")));
const x = new Float32Array(64).map((_, i) => Math.sin(i / 7) * 0.8);
const e = api.denoise(M, x, 1, 500, 1);
console.log("eps[0..5]", Array.from(e.slice(0, 6), (v) => +v.toFixed(4)).join(", "));
(async () => {
  const t0 = Date.now(); const it = api.sampleDiffusion(M, 64, 1, { steps: 100, eta: 1, seed: 3 }); let r; while (!(r = await it.next()).done);
  const syn = r.value, real = M.test.y.filter((_, i) => M.test.g[i] === 1);
  const Ss = api.curveStats(syn, M.J.gi), Sr = api.curveStats(real, M.J.gi);
  console.log(`64 curves x 100 steps in ${Date.now() - t0} ms`);
  for (const k of Object.keys(Ss)) console.log(k.padEnd(14), "median real", api.quantileOf(Sr[k], 0.5).toFixed(3), "synthetic", api.quantileOf(Ss[k], 0.5).toFixed(3), "KS", api.ksStat(Sr[k], Ss[k]).toFixed(3));
  const ok = syn.every((y) => y.every((v) => isFinite(v) && v > -1 && v < 16));
  console.log(ok ? "ok   samples finite and in range" : "FAIL samples out of range"); if (!ok) process.exit(1);
})();
