"""Measurement-quality, power, and dataset-verification checks (exploratory). Run after 02_analyze.py."""
import sys, os, glob, re; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, pandas as pd, importlib
from scipy import stats
a = importlib.import_module('02_analyze')
beh, ROOT, T, PRED = a.beh, a.ROOT, a.T, a.PRED
D = T[T.primary_included]
ids = [int(s[1:]) for s in D.subject]
# 0. dataset verification
print('== dataset verification ==')
for f in sorted(glob.glob(f"{a.F}/S*_RestingState.npz"))[:0]: pass
rs = {int(re.findall(r'S(\d+)_', f)[0]): int(np.load(f)['n_samples']) for f in glob.glob(f"{a.F}/S*_RestingState.npz")}
print('rest files', len(rs), 'duration s min/median/max', min(rs.values()) / 1000, np.median(list(rs.values())) / 1000, max(rs.values()) / 1000)
ntr = beh.groupby(['subj', 'sess']).n_trials.sum()
print('session files', len(ntr), 'trials per session', ntr.value_counts().to_dict(), 'runs per session', beh.groupby(['subj', 'sess']).size().value_counts().to_dict())
print('sessions per subject', beh.groupby('subj').sess.apply(lambda x: ''.join(map(str, sorted(set(x))))).value_counts().to_dict())
print('task order per session (run_in_sess -> task) consistent:', beh.groupby('run_in_sess').task.agg(lambda x: set(x)).to_dict())
print('invalid-trial rate overall %.1f%%; runs with <5 valid trials: %d of %d' % (100 * beh.invalid.sum() / beh.n_trials.sum(), beh.pvc.isna().sum(), len(beh)))
print('groups (all 37):', T.group.value_counts().to_dict(), ' primary sample:', D.group.value_counts().to_dict())
print('interval days primary: median %.0f range %d-%d' % (D.interval_days.median(), D.interval_days.min(), D.interval_days.max()))
print('S06 session-2 vs session-1 mean PVC (flagged unreliable):', beh[(beh.subj == 6)].groupby('sess').pvc.mean().round(1).to_dict())
# 1. slope reliability: odd vs even runs (global run index), task-adjusted
rows = []
for s in ids:
    g = beh[(beh.subj == s) & beh.reliable].sort_values('run_global')
    o = (g.run_global.values % 2 == 1)
    y, x, t = g.pvc.values, g.run_global.values.astype(float), g.task.values
    rows.append((a.ols_slope(y[o], x[o], t[o]), a.ols_slope(y[~o], x[~o], t[~o])))
R = np.array(rows); m = ~np.isnan(R).any(1); r = np.corrcoef(R[m].T)[0, 1]
print(f'== reliability ==\nslope split-half (odd/even runs) n={m.sum()} r={r:.2f}, Spearman-Brown={2*r/(1+r):.2f}')
# 2. predictor reliability: odd/even epochs (rest) and odd/even trials (ITI)
for key in ('rest_car', 'iti_car'):
    res = []
    for s in ids:
        P = PRED[s][key]['P_ok']; idx = [a.LAB.index(c) for c in a.ROI['frontal']]
        f = lambda Q: np.mean(np.log10(Q[:, idx, 8:13].mean(-1).mean(0)))
        res.append((f(P[::2]), f(P[1::2])))
    R = np.array(res); r = np.corrcoef(R.T)[0, 1]
    print(f'{key} frontal alpha split-half r={r:.3f}, SB={2*r/(1+r):.3f}')
# 3. physiological sanity
for key, src in (('', 'rest'), ('_iti', 'ITI')):
    print(f'{src}: mean frontal log alpha {D["frontal_alpha"+key].mean():.2f}, posterior {D["posterior_alpha"+key].mean():.2f}, '
          f'paired t posterior>frontal p={stats.ttest_rel(D["posterior_alpha"+key], D["frontal_alpha"+key]).pvalue:.2g}, '
          f'frontal-posterior r={np.corrcoef(D["frontal_alpha"+key], D["posterior_alpha"+key])[0,1]:.2f}')
print('mean bad channels rest/ITI', D.n_badch_rest.mean(), D.n_badch_iti.mean(), 'mean epochs/trials kept', D.n_units_eeg_rest.mean(), D.n_units_eeg_iti.mean())
# 4. power
n = len(D)
for rr in (.5, .3):
    zc = stats.norm.ppf(.975); pw = 1 - stats.norm.cdf(zc - np.arctanh(rr) * np.sqrt(n - 3)) + stats.norm.cdf(-zc - np.arctanh(rr) * np.sqrt(n - 3))
    print(f'== power == n={n}: power for r={rr}: {pw:.2f}')
zc = stats.norm.ppf(.975) + stats.norm.ppf(.8); print('MDE r (80%% power, n=%d): %.2f' % (n, np.tanh(zc / np.sqrt(n - 3))))
# 5. group learning
print('== learning ==')
for c in ('slope', 'slope_LR', 'slope_UD', 'slope_s1', 'gain_s2_s1', 'slope_within_sa', 'sess_effect_sa'):
    print(f'{c}: mean {D[c].mean():.3f} sd {D[c].std():.3f} t-test vs 0 p={stats.ttest_1samp(D[c], 0, nan_policy="omit").pvalue:.3g}')
bb = beh[beh.reliable & beh.subj.isin(ids)]
print('mean PVC by session x part x task:\n', bb.groupby(['sess', 'part', 'task']).pvc.mean().round(1).unstack())
print('slope by group:', D.groupby('group').slope.agg(['mean', 'std', 'count']).round(3).to_dict())
print('ANOVA slope ~ group p=%.3f' % stats.f_oneway(*[g.slope.values for _, g in D.groupby('group')]).pvalue)
