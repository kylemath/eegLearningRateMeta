"""Measurement-quality / power / design checks (exploratory). Run after 02_analyze.py."""
import sys, os, json; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, pandas as pd, importlib
from scipy import stats
a = importlib.import_module('02_analyze')
ROOT, cells, runs, O = a.ROOT, a.cells, a.runs, a.O
D = pd.read_csv(f"{ROOT}/results/subject_table_full.csv", index_col=0)
rng = np.random.default_rng(7)
sb = lambda r: 2 * r / (1 + r)
# 0. design verification
print('subjects', len(a.SUBJ), 'runs per subject', runs.groupby('subj').size().value_counts().to_dict())
print('runs per subject x day', runs.groupby(['subj', 'day']).size().unstack().apply(lambda c: c.value_counts().to_dict()).to_dict())
print('trials per run', runs.n.value_counts().to_dict())
print('conditions x day (n subjects with cell):\n', cells.groupby(['cond', 'day']).size().unstack())
print('outcome totals: hits %d misses %d aborts %d' % (runs.hits.sum(), runs.misses.sum(), runs.aborts.sum()))
# day-1 run order from zip timestamps (if informative)
z = np.load(f"{ROOT}/feats/Subject{a.SUBJ[0]:02d}.npz", allow_pickle=True); zi = json.loads(str(z['zinfo']))
print('zip member datetimes (first subject, first 6):', zi[:6])
# 1. slope reliability
r1 = stats.pearsonr(D.slope_odd, D.slope_even)[0]
print(f'slope split-half (odd/even trials within each cell) r={r1:.2f}, Spearman-Brown={sb(r1):.2f}')
cs = [c for c in O.columns if c.startswith('cs_')]
rs = []
for _ in range(200):
    perm = rng.permutation(a.CONDS); h1, h2 = set(perm[:5]), set(perm[5:])
    s1 = [a.fe_slope(cells[(cells.subj == s) & cells.cond.isin(h1)], mincells=2) for s in D.index]
    s2 = [a.fe_slope(cells[(cells.subj == s) & cells.cond.isin(h2)], mincells=2) for s in D.index]
    m = ~(np.isnan(s1) | np.isnan(s2)); rs.append(stats.pearsonr(np.array(s1)[m], np.array(s2)[m])[0])
print(f'slope split-half (random condition halves, 200 splits) mean r={np.mean(rs):.2f}, SB={sb(np.mean(rs)):.2f}')
r2 = stats.pearsonr(O.loc[D.index, 'slope_2D'].astype(float), O.loc[D.index, 'slope_1D'].astype(float))
print(f'1D (day2-day1) slope vs 2D (days3-5) slope r={r2[0]:.2f} p={r2[1]:.3f}')
# 2. predictor reliability
po = a.roi_table({s: a.predictors(s, trials='odd') for s in D.index}); pe = a.roi_table({s: a.predictors(s, trials='even') for s in D.index})
r3 = stats.pearsonr(po.frontal_alpha, pe.frontal_alpha)[0]
print(f'frontal alpha split-half (odd/even trials) r={r3:.3f}, SB={sb(r3):.3f}')
print(f'mean frontal log alpha={D.frontal_alpha.mean():.2f}, posterior={D.posterior_alpha.mean():.2f}, frontal-posterior r={stats.pearsonr(D.frontal_alpha, D.posterior_alpha)[0]:.2f}')
print('day-1 trials used per subject: min %d median %d; bad channels: max %d' % (D.n_trials.min(), D.n_trials.median(), D.n_badch.max()))
# 3. power
n = len(D)
for rr in (.5, .3):
    zc = stats.norm.ppf(.975); pw = 1 - stats.norm.cdf(zc - np.arctanh(rr) * np.sqrt(n - 3)) + stats.norm.cdf(-zc - np.arctanh(rr) * np.sqrt(n - 3))
    print(f'power to detect r={rr} at n={n}: {pw:.2f}')
print('MDE r (80%% power, n=%d): %.2f' % (n, np.tanh((stats.norm.ppf(.975) + stats.norm.ppf(.8)) / np.sqrt(n - 3))))
# 4. group learning
print('group slope mean %.2f pp/day (SD %.2f), t-test p=%.4g' % (D.slope.mean(), D.slope.std(), stats.ttest_1samp(D.slope, 0).pvalue))
print('2D-only slope mean %.2f p=%.4g; 1D day2-day1 mean %.2f p=%.4g' % (D.slope_2D.mean(), stats.ttest_1samp(D.slope_2D, 0).pvalue, D.slope_1D.mean(), stats.ttest_1samp(D.slope_1D, 0).pvalue))
print('mean PVC by condition x day:\n', cells.groupby(['cond', 'day']).pvc.mean().unstack().round(1))
print('abort rate by day:', (runs.groupby('day').aborts.sum() / runs.groupby('day').n.sum()).round(3).to_dict())
print('mixed model:', json.load(open(f"{ROOT}/results/regressions.json"))['mixed_model'])
print('corr among outcome definitions:\n', D[['slope', 'slope_meanz', 'slope_blup', 'slope_2D', 'slope_1D', 'slope_log', 'lastfirst', 'slope_run']].corr().round(2))
