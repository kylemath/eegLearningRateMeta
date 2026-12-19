"""Behaviour: per-trial movement smoothness (NARJ) recomputed from stored 3D Go-phase trajectories, following
Ozdenizci et al. 2019 (SMC; arXiv 1907.09533, Sec. II-C): differentiate position in each dimension, take speed magnitude,
differentiate speed twice, rectify, average over the movement, multiply by movement duration^3; natural log.
Derivatives are taken per sample (no 1/dt), positions in metres (stored values / 1000), duration in seconds -- this
reproduces the paper's scale (subject means clustering near -7.75). Only a constant offset depends on these unit
choices; the log makes it irrelevant for slopes/correlations.
Performance used here = -NARJ (higher = smoother = better), so a positive learning slope = improvement.
The actual 0-100 on-screen score is not stored in the dataset and its mapping is not published; it was an inverse,
monotone mapping of NARJ, so -NARJ is used directly.
"""
import glob, os, re, numpy as np, pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FS_MO = 960.0


def narj(x):
    if x.shape[0] < 10:
        return np.nan
    p = x.astype(float) / 1000.0
    sp = np.linalg.norm(np.diff(p, axis=0), axis=1)
    j = np.diff(sp, 2)
    T = x.shape[0] / FS_MO
    return np.log(np.mean(np.abs(j)) * T ** 3)


def trial_table(sub):
    z = np.load(f"{ROOT}/feats/{sub}.npz", allow_pickle=True)
    mo = z["motion"]
    rows = []
    for i, x in enumerate(mo):
        n = x.shape[0]
        valid = (n > 0) and (n <= 10 * FS_MO)
        rows.append(dict(subject=sub, trial=i + 1, block=i // 50 + 1, weighted=int(i // 50 in (2, 3)),
                         n_samp=n, dur=n / FS_MO, valid=valid, narj=narj(x) if valid else np.nan))
    t = pd.DataFrame(rows)
    t["perf"] = -t["narj"]
    # paper's trimming: drop trials with NARJ > 3 SD from the subject mean, computed within each analysis window
    t["ok12"] = False
    m = t.valid & (t.trial <= 100)
    mu, sd = t.loc[m, "narj"].mean(), t.loc[m, "narj"].std()
    t.loc[m, "ok12"] = (np.abs(t.loc[m, "narj"] - mu) <= 3 * sd)
    t["ok_all"] = False
    m = t.valid
    mu, sd = t.loc[m, "narj"].mean(), t.loc[m, "narj"].std()
    t.loc[m, "ok_all"] = (np.abs(t.loc[m, "narj"] - mu) <= 3 * sd)
    return t


def all_trials():
    subs = sorted([os.path.basename(f)[:-4] for f in glob.glob(f"{ROOT}/feats/S*.npz")], key=lambda s: int(s[1:]))
    return pd.concat([trial_table(s) for s in subs], ignore_index=True)


def ols_slope(x, y):
    m = ~(np.isnan(x) | np.isnan(y))
    if m.sum() < 5:
        return np.nan
    return np.polyfit(x[m], y[m], 1)[0]


def outcomes(t):
    """Per-subject learning measures from one subject's trial table t."""
    o = {}
    a = t[t.ok12]                                     # blocks 1-2, trimmed
    b1 = a[a.trial <= 50]
    o["n_b12"] = len(a); o["n_b1"] = len(b1)
    # PRIMARY: OLS slope of performance on ln(trial index), trials 1-100 (unweighted blocks 1-2)
    o["slope_log12"] = ols_slope(np.log(a.trial.values.astype(float)), a.perf.values)
    o["slope_lin_b1"] = ols_slope(b1.trial.values.astype(float), b1.perf.values)     # linear, block 1
    o["slope_lin12"] = ols_slope(a.trial.values.astype(float), a.perf.values)        # linear, blocks 1-2
    o["slope_log_b1"] = ols_slope(np.log(b1.trial.values.astype(float)), b1.perf.values)
    o["baseline_perf"] = a[a.trial <= 10].perf.mean()                                 # first 10 trials
    o["baseline20"] = a[a.trial <= 20].perf.mean()
    o["mean_perf12"] = a.perf.mean()
    o["late12"] = a[a.trial > 80].perf.mean()
    o["gain12"] = o["late12"] - o["baseline_perf"]                                  # trials 81-100 minus 1-10
    # exponential fit perf = c - A*exp(-(trial-1)/tau): learning amount A and rate 1/tau (bounded fit)
    try:
        from scipy.optimize import curve_fit
        x, y = a.trial.values.astype(float), a.perf.values
        f = lambda x, c, A, tau: c - A * np.exp(-(x - 1) / tau)
        p, _ = curve_fit(f, x, y, p0=[y[-20:].mean(), y[-20:].mean() - y[:5].mean(), 10], bounds=([-np.inf, -10, 0.5], [np.inf, 10, 500]), maxfev=20000)
        o["exp_c"], o["exp_A"], o["exp_tau"] = p
    except Exception:
        o["exp_c"] = o["exp_A"] = o["exp_tau"] = np.nan
    # all 250 trials
    c = t[t.ok_all]
    o["n_all"] = len(c)
    X = np.column_stack([np.ones(len(c)), np.log(c.trial.values.astype(float)), c.weighted.values])
    beta = np.linalg.lstsq(X, c.perf.values, rcond=None)[0]
    o["slope_log_all_wdummy"] = beta[1]; o["weight_effect"] = beta[2]
    X = np.column_stack([np.ones(len(c)), c.trial.values.astype(float), c.weighted.values])
    o["slope_lin_all_wdummy"] = np.linalg.lstsq(X, c.perf.values, rcond=None)[0][1]
    bm = c.groupby("block").perf.mean()
    o["gain_b5_b1"] = bm.get(5, np.nan) - bm.get(1, np.nan)
    for k in range(1, 6):
        o[f"block{k}_mean"] = bm.get(k, np.nan)
    # adaptation to weight: initial cost (first 10 of block 3 minus last 10 of block 2), and within-weight slope (blocks 3-4, ln-index)
    o["weight_cost"] = c[(c.trial > 100) & (c.trial <= 110)].perf.mean() - c[(c.trial > 90) & (c.trial <= 100)].perf.mean()
    w = c[(c.trial > 100) & (c.trial <= 200)]
    o["weight_adapt_slope"] = ols_slope(np.log(w.trial.values - 100.0), w.perf.values)
    o["washout_cost"] = c[(c.trial > 200) & (c.trial <= 210)].perf.mean() - c[(c.trial > 190) & (c.trial <= 200)].perf.mean()
    # split-half reliability helpers: slopes on odd vs even trials (primary definition)
    for nm, sel in (("odd", a.trial % 2 == 1), ("even", a.trial % 2 == 0)):
        s = a[sel]; o[f"slope_log12_{nm}"] = ols_slope(np.log(s.trial.values.astype(float)), s.perf.values)
    o["n_false_or_invalid_12"] = int((~t[t.trial <= 100].valid).sum())
    return o


def subject_outcomes(T):
    return pd.DataFrame({s: outcomes(g) for s, g in T.groupby("subject")}).T
