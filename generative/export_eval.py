"""Evaluate the trained diffusion model on held-out regions and export it for the browser.

Writes model/covid19_jhu_ddpm.json with float16 weights, a sample
of held-out (test) and training windows for comparisons in the page, and the offline
evaluation numbers.
"""
import base64, json, sys, os
from pathlib import Path
import numpy as np

BASE = Path(__file__).resolve().parent
OUT_FILE = BASE / "model" / "covid19_jhu_ddpm.json"

_m = sys.argv[1] if len(sys.argv) > 1 else ("model_ema2.npz" if (BASE / "model_ema2.npz").exists() else "model_ema.npz")
W = np.load(_m if os.path.isabs(_m) else BASE / _m); D = np.load(BASE / "data" / "windows.npz"); meta = json.load(open(BASE / "data" / "meta.json"))
mu, sd = float(W["mu"]), float(W["sd"]); abar = W["abar"]; freqs = W["freqs"]
L, H = W["Win"].shape; E = W["Wt1"].shape[0]; NB = sum(1 for k in W.files if k.endswith("a") and k.startswith("W") and k[1:-1].isdigit()); T = len(abar)
silu = lambda x: x / (1 + np.exp(-x))

def net(x, t, g):
    a = (np.full(len(x), t, float)[:, None] / T * 1000.0) * freqs[None, :]
    te = np.concatenate([np.sin(a), np.cos(a)], 1)
    tv = silu(te @ W["Wt1"] + W["bt1"]) @ W["Wt2"] + W["bt2"]
    h = x @ W["Win"] + W["bin"] + tv + W["G"][g]
    for b in range(NB):
        u = silu(h) @ W[f"W{b}a"] + W[f"b{b}a"]
        h = h + silu(u) @ W[f"W{b}b"] + W[f"b{b}b"]
    return silu(h) @ W["Wout"] + W["bout"]

LO, HI = (0 - mu) / sd - 0.3, (np.log1p(3e6) - mu) / sd
def sample(n, g, steps=50, eta=0.0, seed=0):
    r = np.random.default_rng(seed)
    ts = np.unique(np.linspace(T, 1, steps).round().astype(int))[::-1]
    x = r.normal(size=(n, L)); gg = np.full(n, g)
    for i, t in enumerate(ts):
        a = abar[t - 1]; ap = abar[ts[i + 1] - 1] if i + 1 < len(ts) else 1.0
        e = net(x, t, gg)
        x0 = np.clip((x - np.sqrt(1 - a) * e) / np.sqrt(a), LO, HI)
        e = (x - np.sqrt(a) * x0) / np.sqrt(1 - a)
        s = eta * np.sqrt((1 - ap) / (1 - a) * (1 - a / ap)) if ap < 1 else 0.0
        x = np.sqrt(ap) * x0 + np.sqrt(max(0.0, 1 - ap - s * s)) * e + s * r.normal(size=x.shape)
    return x * sd + mu        # y = log(1 + daily cases)

# ---- statistics computed identically in the page
GI_MEAN, GI_SD = 5.2, 1.7
def stats(Y):
    t = np.arange(L)
    g = np.diff(Y, axis=1)
    out = {}
    out["level"] = Y.mean(1)
    out["peak_day"] = Y.argmax(1).astype(float)
    out["range"] = Y.max(1) - Y.min(1)
    # growth rate from a log-linear fit over the first 21 days, and the implied R
    tt = t[:21] - t[:21].mean()
    r = ((Y[:, :21] - Y[:, :21].mean(1, keepdims=True)) * tt).sum(1) / (tt * tt).sum()
    k, th = (GI_MEAN / GI_SD) ** 2, GI_SD ** 2 / GI_MEAN
    out["growth_rate"] = r
    out["R_from_growth"] = np.clip(1 + r * th, 1e-6, None) ** k
    out["growth_sd"] = g.std(1)
    gc = g - g.mean(1, keepdims=True)
    out["acf7"] = (gc[:, 7:] * gc[:, :-7]).sum(1) / np.maximum((gc * gc).sum(1), 1e-12)
    return out

def ks(a, b):
    a, b = np.sort(a), np.sort(b); x = np.concatenate([a, b])
    return float(np.max(np.abs(np.searchsorted(a, x, "right") / len(a) - np.searchsorted(b, x, "right") / len(b))))

rng = np.random.default_rng(1)
Xte, Gte, Xtr, Gtr = D["Xte"], D["Gte"], D["Xtr"], D["Gtr"]
report = {}
for g in (0, 1):
    real = Xte[Gte == g]; train = Xtr[Gtr == g]
    syn = sample(min(2000, max(500, len(real))), g, 100, 1.0, seed=10 + g)
    Sr, Ss, St = stats(real), stats(syn), stats(train[rng.choice(len(train), min(len(train), 2000), replace=False)])
    rep = {}
    for k in Sr:
        rep[k] = {"ks_syn_vs_test": ks(Sr[k], Ss[k]), "ks_train_vs_test": ks(Sr[k], St[k]),
                  "median_test": float(np.median(Sr[k])), "median_syn": float(np.median(Ss[k]))}
    # memorisation: distance from each synthetic / test window to its nearest training window
    trs = train[rng.choice(len(train), min(len(train), 3000), replace=False)]
    def nn(A):
        d = ((A[:, None, :] - trs[None, :, :]) ** 2).mean(2)
        return np.sqrt(d.min(1))
    rep["nn_rmse_syn_to_train_median"] = float(np.median(nn(syn[:500])))
    rep["nn_rmse_test_to_train_median"] = float(np.median(nn(real[rng.choice(len(real), min(500, len(real)), replace=False)])))
    rep["n_test"] = int(len(real)); rep["n_syn"] = int(len(syn))
    report["countries" if g == 0 else "us_states"] = rep
print(json.dumps(report, indent=1))

def b64_f16(a): return base64.b64encode(np.asarray(a, np.float16).tobytes()).decode()
def b64_u16(a): return base64.b64encode(np.asarray(a, np.uint16).tobytes()).decode()
params = {k: {"shape": list(W[k].shape), "data": b64_f16(W[k])} for k in W.files if k not in ("abar", "mu", "sd", "freqs")}

def pick(X, G, M, n, seed):
    r = np.random.default_rng(seed); idx = r.choice(len(X), min(n, len(X)), replace=False)
    return {"y": b64_u16(np.round(X[idx] * 1000)), "g": [int(G[i]) for i in idx], "meta": [M[i] for i in idx], "n": int(len(idx))}

out = {
    "name": "Score-based model of COVID-19 incidence curves",
    "version": "1.0",
    "data_source": {"name": "COVID-19 Data Repository by the Center for Systems Science and Engineering (CSSE) at Johns Hopkins University",
                    "url": "https://github.com/CSSEGISandData/COVID-19", "license": "CC BY 4.0",
                    "citation": "Dong E, Du H, Gardner L (2020). An interactive web-based dashboard to track COVID-19 in real time. Lancet Infect Dis 20(5):533-534. doi:10.1016/S1473-3099(20)30120-1",
                    "period": f"{meta['first']} to {meta['last']}"},
    "description": "Each sample is 64 days of y = log(1 + 7-day mean of daily new confirmed cases) for a country (group 0) or a US state (group 1). Denoising diffusion (variance preserving, cosine schedule, T = 1000), epsilon-prediction MLP with residual blocks.",
    "L": int(L), "H": int(H), "E": int(E), "NB": int(NB), "T": int(T), "mu": mu, "sd": sd, "groups": ["countries", "US states"],
    "abar": b64_f16(abar.astype(np.float32)) if False else [float(x) for x in abar],
    "freqs": [float(x) for x in freqs], "params": params,
    "test": pick(Xte, Gte, meta["test_meta"], 700, 3), "train": pick(Xtr, Gtr, meta["train_meta"], 900, 4),
    "test_regions": meta["test_regions"], "n_train_windows": int(len(Xtr)), "n_test_windows": int(len(Xte)),
    "gi": {"mean": GI_MEAN, "sd": GI_SD}, "offline_evaluation": report,
}
OUT_FILE.parent.mkdir(parents=True, exist_ok=True)
json.dump(out, open(OUT_FILE, "w"), separators=(",", ":"))
print("written", OUT_FILE, os.path.getsize(OUT_FILE) // 1024, "KB")
