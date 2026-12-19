"""Measurement-quality / power / order checks (exploratory). Run after 02_analyze.py."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, pandas as pd, importlib
from scipy import stats
a = importlib.import_module('02_analyze')
ROOT = a.ROOT
D = pd.read_csv(f"{ROOT}/results/subject_table_full.csv", index_col=0)
subs = list(D.index)
sb = lambda r: 2 * r / (1 + r)
# 1. predictor split-half (odd/even epochs) and test-retest across sessions
for rec in ('RS_Beg_EC', 'RS_Beg_EO'):
    o = a.predictors(rec, split=0); e = a.predictors(rec, split=1)
    ss = [s for s in subs if s in o and s in e]
    r = pd.Series([o[s]['frontal_alpha'] for s in ss]).corr(pd.Series([e[s]['frontal_alpha'] for s in ss]))
    print(f'{rec} S1 frontal alpha split-half (odd/even 2-s epochs) n={len(ss)} r={r:.2f} SB={sb(r):.2f}')
S = {k: a.predictors('RS_Beg_EC', ses=k) for k in (1, 2, 3)}
for k1, k2 in ((1, 2), (1, 3), (2, 3)):
    ss = [s for s in subs if s in S[k1] and s in S[k2]]
    r = np.corrcoef([S[k1][s]['frontal_alpha'] for s in ss], [S[k2][s]['frontal_alpha'] for s in ss])[0, 1]
    print(f'EC frontal alpha test-retest S{k1}-S{k2}: n={len(ss)} r={r:.2f}')
T = a.predictors(None, avg_recs=['MATBmed', 'MATBdiff'])
ss = [s for s in subs if s in T]
print('EC rest vs MATB-task frontal alpha (S1) r=%.2f' % np.corrcoef(D.loc[ss, 'frontal_alpha'], [T[s]['frontal_alpha'] for s in ss])[0, 1])
print('EC vs EO frontal alpha r=%.2f' % np.corrcoef(*D[['frontal_alpha', 'frontal_alpha_eo']].dropna().values.T)[0, 1])
print('mean log alpha frontal %.2f posterior %.2f; frontal-posterior r=%.2f' % (D.frontal_alpha.mean(), D.posterior_alpha.mean(), np.corrcoef(D.frontal_alpha, D.posterior_alpha)[0, 1]))
print('epochs kept (EC S1): min %d median %d; bad channels mean %.2f' % (D.n_epochs.min(), D.n_epochs.median(), D.n_bad.mean()))
# 2. slope reliability: parallel forms (Med-level slope vs Diff-level slope)
SES = a.SES
sm_ = a.slopes('lvl_Med'); sd_ = a.slopes('lvl_Diff'); se_ = a.slopes('lvl_Easy')
ss = [s for s in subs if s in sm_.index and s in sd_.index]
r = np.corrcoef(sm_.loc[ss, 'slope'], sd_.loc[ss, 'slope'])[0, 1]
print(f'slope parallel-forms reliability (Med vs Diff level slopes) n={len(ss)} r={r:.2f}, SB (for Med+Diff mean)={sb(r):.2f}')
ss2 = [s for s in ss if s in se_.index]
print('Easy vs Diff slope r=%.2f; Easy vs Med r=%.2f' % (np.corrcoef(se_.loc[ss2, 'slope'], sd_.loc[ss2, 'slope'])[0, 1], np.corrcoef(se_.loc[ss2, 'slope'], sm_.loc[ss2, 'slope'])[0, 1]))
for k in (1, 2, 3):
    g = SES[SES.session == k]
    print(f'S{k}: Med vs Diff composite r={g[["lvl_Med","lvl_Diff"]].corr().iloc[0,1]:.2f}')
w = SES.pivot(index='subject', columns='session', values='primary')
print('composite stability: S1-S2 r=%.2f S2-S3 r=%.2f S1-S3 r=%.2f' % (w[1].corr(w[2]), w[2].corr(w[3]), w[1].corr(w[3])))
# reliability-implied ceiling on observable r
rel_x = None
# 3. group learning
print('group composite by session:\n', SES.groupby('session')[['primary', 'all_levels', 'lvl_Easy', 'lvl_Med', 'lvl_Diff'] + [c for c in SES if c.startswith('cmp_')]].mean().round(3).to_string())
t = stats.ttest_1samp(D.slope, 0); print('mean slope %.3f (SD %.3f), t=%.2f p=%.2g, n=%d' % (D.slope.mean(), D.slope.std(), t.statistic, t.pvalue, len(D)))
# 4. order effects on run composite (mixed: subject FE)
import statsmodels.formula.api as smf
Rr = pd.read_csv(f"{ROOT}/results/matb_runs_scored.csv")
f = smf.ols('comp ~ C(level) + C(session) + pos + n_prev_matb + C(subject)', data=Rr).fit()
print('order effects on run composite: pos b=%.3f p=%.3g; n_prev_matb b=%.3f p=%.3g; session2 b=%.3f session3 b=%.3f' % (
    f.params['pos'], f.pvalues['pos'], f.params['n_prev_matb'], f.pvalues['n_prev_matb'], f.params['C(session)[T.2]'], f.params['C(session)[T.3]']))
NB = a.NB
NB['lvorder'] = NB.apply(lambda r: ''.join(x[5] for x in sorted(['MATB_Easy', 'MATB_Med', 'MATB_Diff'], key=lambda l: r['pos_' + l])), axis=1)
print('MATB level orders (E/M/D) across 87 sessions:', NB.lvorder.value_counts().to_dict())
print('mean position by session:\n', NB.groupby('session')[['pos_MATB_Easy', 'pos_MATB_Med', 'pos_MATB_Diff']].mean().round(2).to_string())
# 5. power
n = len(D); zc = stats.norm.ppf(.975)
for rho in (.5, .3):
    pw = 1 - stats.norm.cdf(zc - np.arctanh(rho) * np.sqrt(n - 3)) + stats.norm.cdf(-zc - np.arctanh(rho) * np.sqrt(n - 3))
    print(f'power (two-sided .05) for r={rho} at n={n}: {pw:.2f}')
print('MDE r (80%% power, n=%d): %.2f' % (n, np.tanh((zc + stats.norm.ppf(.8)) / np.sqrt(n - 3))))
