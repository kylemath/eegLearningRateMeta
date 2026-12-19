"""Measurement-quality / power checks (exploratory). Run after 02_analyze_wang.py."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd, importlib
from scipy import stats
a = importlib.import_module('02_analyze_wang')
ROOT, FB = a.ROOT, a.FB
A = pd.read_csv(f"{ROOT}/results/subject_table_primary.csv", index_col=0)
# 1. slope split-half reliability: odd vs even runs of the primary 10-run series (Spearman-Brown)
PR_ = pd.read_csv(f"{ROOT}/results/primary_runs.csv")
rows = []
for s, g in PR_.groupby('subj'):
    if s not in A.index: continue
    g = g.dropna(subset=['pvc_run']); x = g.x.values.astype(float); y = g.pvc_run.values
    o, e = x % 2 == 1, x % 2 == 0
    if o.sum() >= 3 and e.sum() >= 3: rows.append((np.polyfit(x[o], y[o], 1)[0], np.polyfit(x[e], y[e], 1)[0]))
R = np.array(rows); r = np.corrcoef(R.T)[0, 1]
print(f'primary slope split-half (odd/even runs) n={len(R)} r={r:.2f}, Spearman-Brown={2*r/(1+r):.2f}')
# 1b. 2D-phase session slope reliability (odd/even sessions), subjects with >=6 2D sessions -- rarely possible; skipped if n<5
# 2. predictor split-half reliability: odd vs even trials (from the Stieger predictors() output)
res = []
for s in A.index:
    pr = a.predictors(a.feat_files(s, 'sess01_run01'))
    idx = [a.LAB.index(c) for c in a.ROI['frontal']]; pidx = [a.LAB.index(c) for c in a.ROI['posterior']]
    f = lambda Q, ii: np.mean(np.log10(Q[ii, 8:13].mean(-1)))
    res.append((f(pr['P_oddeven'][0], idx), f(pr['P_oddeven'][1], idx), A.loc[s, 'frontal_alpha'], A.loc[s, 'posterior_alpha']))
R = np.array(res); r = np.corrcoef(R[:, 0], R[:, 1])[0, 1]
print(f'frontal alpha split-half trials r={r:.2f}, SB={2*r/(1+r):.2f}; mean frontal log alpha={R[:,2].mean():.2f}, posterior={R[:,3].mean():.2f}, '
      f'frontal-posterior corr={np.corrcoef(R[:,2],R[:,3])[0,1]:.2f}')
# 2b. cross-source stability: sess01_run01 vs run0 (self-matched) vs all session 1
for c in ('frontal_alpha_run0', 'frontal_alpha_sess1all', 'frontal_alpha_first2'):
    m = A[c].notna(); print(f'frontal alpha primary vs {c}: r={np.corrcoef(A.frontal_alpha[m], A[c][m])[0,1]:.2f} (n={m.sum()})')
# 3. power
n = len(A); zc = stats.norm.ppf(.975) + stats.norm.ppf(.8)
print(f'MDE r (80% power, n={n}): {np.tanh(zc / np.sqrt(n - 3)):.2f}')
for rr in (.5, .3):
    z = np.arctanh(rr) * np.sqrt(n - 3); pw = 1 - stats.norm.cdf(1.96 - z) + stats.norm.cdf(-1.96 - z)
    print(f'power for r={rr} at n={n}: {pw:.2f}')
nb = (A.group == 'BCI2000Control').sum(); z = np.arctanh(.5) * np.sqrt(nb - 3)
print(f'power for r=.5 within BCI2000Control (n={nb}): {1 - stats.norm.cdf(1.96 - z):.2f}')
# 4. learning: mean slope by group, test vs 0, group differences
print('mean slope %.2f pp/session, t vs 0 p=%.4g' % (A.slope.mean(), stats.ttest_1samp(A.slope, 0).pvalue))
print(A.groupby('group').slope.agg(['mean', 'std', 'count']).round(2))
print('group ANOVA on slope p=%.4g' % stats.f_oneway(*[g.slope.values for _, g in A.groupby('group')]).pvalue)
print('group ANOVA on frontal alpha p=%.4g' % stats.f_oneway(*[g.frontal_alpha.values for _, g in A.groupby('group')]).pvalue)
print(A.groupby('group').frontal_alpha.agg(['mean', 'std']).round(2))
print('valid runs per subject:', A.n_runs.value_counts().to_dict())
print('mean primary-run PVC by group x run:\n', PR_.merge(A[['group']], left_on='subj', right_index=True, suffixes=('_r', '')).groupby(['group', 'x']).pvc_run.mean().unstack().round(1))
S2 = pd.read_csv(f"{ROOT}/results/session_pvc_2D.csv").merge(A[['group']], left_on='subj', right_index=True)
print('mean 2D PVC by group x session:\n', S2.groupby(['group', 'sess']).pvc.mean().unstack().round(1))
for c in ('slope', 'slope_oacc', 'slope_2D'):
    print(f'{c}: mean %.2f, t vs 0 p=%.3g, n=%d' % (A[c].mean(), stats.ttest_1samp(A[c].dropna(), 0).pvalue, A[c].notna().sum()))
