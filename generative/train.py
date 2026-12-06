"""Train a small score-based (denoising diffusion) model on 64-day COVID-19 incidence windows.

Model: epsilon prediction (equivalently the score, s(x_t, t) = -eps / sqrt(1 - abar_t)),
variance-preserving forward process with the cosine schedule of Nichol and Dhariwal (2021),
T = 1000. The denoiser is an MLP with sinusoidal time embedding, a group embedding
(country or US state) and residual blocks. Written in plain NumPy with autograd so the
browser implementation (JavaScript) repeats exactly the same arithmetic.
"""
import json, time, sys, runpy
from pathlib import Path
import autograd.numpy as np
from autograd import grad
import numpy as onp

BASE = Path(__file__).resolve().parent
if not (BASE / "data" / "windows.npz").exists():
    print("data/windows.npz not found: running prepare.py first", flush=True)
    runpy.run_path(str(BASE / "prepare.py"), run_name="__main__")
D = onp.load(BASE / "data" / "windows.npz")
Xtr, Gtr, mu, sd = D["Xtr"], D["Gtr"], float(D["mu"]), float(D["sd"])
Z = ((Xtr - mu) / sd).astype(onp.float64)
L, H, E, NB, T = Z.shape[1], 256, 64, 3, 1000
STEPS = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 20000
BATCH, LR = 256, (3e-4 if "resume" in sys.argv else 1e-3)
rng = onp.random.default_rng(7 if "resume" not in sys.argv else 8)
OUT = str(BASE / ("model_ema2.npz" if "resume" in sys.argv else "model_ema.npz"))

s = 0.008
tt = onp.arange(T + 1) / T
f = onp.cos((tt + s) / (1 + s) * onp.pi / 2) ** 2
abar = onp.clip(f[1:] / f[0], 1e-5, 1.0)            # abar_t for t = 1..T

def init(shape, fan_in):
    return rng.normal(0, 1 / onp.sqrt(fan_in), shape)

P = {"Win": init((L, H), L), "bin": onp.zeros(H),
     "Wt1": init((E, H), E), "bt1": onp.zeros(H), "Wt2": init((H, H), H), "bt2": onp.zeros(H),
     "G": rng.normal(0, 0.02, (2, H)),
     "Wout": onp.zeros((H, L)), "bout": onp.zeros(L)}
for b in range(NB):
    P[f"W{b}a"] = init((H, H), H); P[f"b{b}a"] = onp.zeros(H)
    P[f"W{b}b"] = init((H, H), H) * 0.1; P[f"b{b}b"] = onp.zeros(H)

freqs = onp.exp(-onp.log(10000.0) * onp.arange(E // 2) / (E // 2))
def temb(t):
    a = (t[:, None] / T * 1000.0) * freqs[None, :]
    return onp.concatenate([onp.sin(a), onp.cos(a)], axis=1)

def silu(x):
    return x / (1 + np.exp(-x))

def net(P, x, te, g):
    tv = np.dot(silu(np.dot(te, P["Wt1"]) + P["bt1"]), P["Wt2"]) + P["bt2"]
    h = np.dot(x, P["Win"]) + P["bin"] + tv + P["G"][g]
    for b in range(NB):
        u = np.dot(silu(h), P[f"W{b}a"]) + P[f"b{b}a"]
        h = h + np.dot(silu(u), P[f"W{b}b"]) + P[f"b{b}b"]
    return np.dot(silu(h), P["Wout"]) + P["bout"]

def loss(P, x0, t, g, eps):
    a = abar[t - 1][:, None]
    xt = np.sqrt(a) * x0 + np.sqrt(1 - a) * eps
    e = net(P, xt, temb(t.astype(float)), g) - eps
    return np.mean(e * e)

dloss = grad(loss)
if "resume" in sys.argv:
    R = onp.load(BASE / "model_ema.npz"); P = {k: R[k].astype(onp.float64) for k in P}
    print("resumed from model_ema.npz", flush=True)
m = {k: onp.zeros_like(v) for k, v in P.items()}
v = {k: onp.zeros_like(v) for k, v in P.items()}
ema = {k: v.copy() for k, v in P.items()}
b1, b2 = 0.9, 0.999
t0, run = time.time(), 0.0
for step in range(1, STEPS + 1):
    idx = rng.integers(0, len(Z), BATCH)
    x0, g = Z[idx], Gtr[idx]
    t = rng.integers(1, T + 1, BATCH)
    eps = rng.normal(size=x0.shape)
    lr = LR * 0.5 * (1 + onp.cos(onp.pi * step / STEPS)) if step > 500 else LR * step / 500
    gr = dloss(P, x0, t, g, eps)
    for k in P:
        gk = onp.clip(gr[k], -1, 1)
        m[k] = b1 * m[k] + (1 - b1) * gk; v[k] = b2 * v[k] + (1 - b2) * gk * gk
        P[k] = P[k] - lr * (m[k] / (1 - b1 ** step)) / (onp.sqrt(v[k] / (1 - b2 ** step)) + 1e-8)
        ema[k] = 0.999 * ema[k] + 0.001 * P[k] if (step > 1000 or "resume" in sys.argv) else P[k].copy()
    if step % 250 == 0:
        lv = loss(P, x0, t, g, eps); run = lv if run == 0 else 0.9 * run + 0.1 * lv
        print(f"step {step} loss {run:.4f} {time.time() - t0:.0f}s", flush=True)
    if step % 4000 == 0 or step == STEPS:
        onp.savez(OUT, **ema, abar=abar, mu=mu, sd=sd, freqs=freqs)
print("done", flush=True)
