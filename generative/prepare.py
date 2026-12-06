"""Prepare training windows from the JHU CSSE COVID-19 time series.

Source: COVID-19 Data Repository by the Center for Systems Science and Engineering (CSSE)
at Johns Hopkins University, https://github.com/CSSEGISandData/COVID-19 (CC BY 4.0).
Dong E, Du H, Gardner L (2020). An interactive web-based dashboard to track COVID-19 in
real time. Lancet Infect Dis 20(5):533-534. doi:10.1016/S1473-3099(20)30120-1

Each sample is a 64-day window of y = log(1 + 7-day mean of daily new confirmed cases)
for one country (group 0) or one US state (group 1). Regions, not windows, are split
into training and held-out test sets, so the test curves come from places the model
never saw.
"""
import json, sys, urllib.request
from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent
DATA = BASE / "data"
URLS = {
    "confirmed_US.csv": "https://raw.githubusercontent.com/CSSEGISandData/COVID-19/master/csse_covid_19_data/csse_covid_19_time_series/time_series_covid19_confirmed_US.csv",
    "confirmed_global.csv": "https://raw.githubusercontent.com/CSSEGISandData/COVID-19/master/csse_covid_19_data/csse_covid_19_time_series/time_series_covid19_confirmed_global.csv",
}

def download():
    DATA.mkdir(exist_ok=True)
    for name, url in URLS.items():
        f = DATA / name
        if f.exists() and f.stat().st_size > 100000:
            continue
        print(f"downloading {name} (JHU CSSE, about {18 if 'US' in name else 2} MB) ...", flush=True)
        try:
            urllib.request.urlretrieve(url, f)
        except Exception as e:
            sys.exit(f"Could not download {url}: {e}\nDownload it in a browser and save it as {f}")

L, STRIDE, MIN_PEAK = 64, 7, 20.0
rng = np.random.default_rng(2026)

download()
us = pd.read_csv(DATA / "confirmed_US.csv")
gl = pd.read_csv(DATA / "confirmed_global.csv")
date_cols_us = [c for c in us.columns if c[0].isdigit()]
date_cols_gl = [c for c in gl.columns if c[0].isdigit()]
assert date_cols_us == date_cols_gl
dates = pd.to_datetime(date_cols_us, format="%m/%d/%y")

series = {}
skip_us = {"Diamond Princess", "Grand Princess", "American Samoa"}
for st, df in us.groupby("Province_State"):
    if st in skip_us:
        continue
    series[(1, st)] = df[date_cols_us].sum().to_numpy(float)
for ct, df in gl.groupby("Country/Region"):
    if ct in {"Diamond Princess", "MS Zaandam", "Summer Olympics 2020", "Winter Olympics 2022", "Antarctica", "Korea, North"}:
        continue
    series[(0, ct)] = df[date_cols_gl].sum().to_numpy(float)

def smooth_daily(cum):
    d = np.diff(cum, prepend=cum[0])
    d = np.clip(d, 0, None)
    return pd.Series(d).rolling(7, min_periods=1).mean().to_numpy()

regions = []
for (g, name), cum in series.items():
    s = smooth_daily(cum)
    if s.max() < MIN_PEAK:
        continue
    regions.append((g, name, np.log1p(s)))

# split regions 80/20 within each group
train_r, test_r = [], []
for g in (0, 1):
    rs = [r for r in regions if r[0] == g]
    idx = rng.permutation(len(rs))
    k = int(round(0.2 * len(rs)))
    test_r += [rs[i] for i in idx[:k]]
    train_r += [rs[i] for i in idx[k:]]

def windows(rs):
    X, G, meta = [], [], []
    for g, name, y in rs:
        for s0 in range(0, len(y) - L + 1, STRIDE):
            w = y[s0:s0 + L]
            if np.expm1(w).max() < 5:      # skip windows with essentially no cases
                continue
            X.append(w); G.append(g); meta.append((name, str(dates[s0].date())))
    return np.array(X, np.float32), np.array(G, np.int64), meta

Xtr, Gtr, Mtr = windows(train_r)
Xte, Gte, Mte = windows(test_r)
mu, sd = float(Xtr.mean()), float(Xtr.std())
np.savez(DATA / "windows.npz", Xtr=Xtr, Gtr=Gtr, Xte=Xte, Gte=Gte, mu=mu, sd=sd)
json.dump({"train_meta": Mtr, "test_meta": Mte, "train_regions": [r[1] for r in train_r], "test_regions": [r[1] for r in test_r],
           "n_dates": len(dates), "first": str(dates[0].date()), "last": str(dates[-1].date())}, open(DATA / "meta.json", "w"))
print(f"regions: train {len(train_r)} test {len(test_r)}; windows train {len(Xtr)} test {len(Xte)}; mu {mu:.3f} sd {sd:.3f}")
print("test regions:", ", ".join(sorted(r[1] for r in test_r))[:600])
