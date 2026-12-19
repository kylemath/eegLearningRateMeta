"""Measurement-quality / power checks (exploratory). Run after 02_analyze.py."""
import sys, os; sys.path.insert(0, os.path.dirname(__file__))
import numpy as np, pandas as pd, importlib
from scipy import stats
a = importlib.import_module('02_analyze')
beh, ROOT = a.beh, a.ROOT
# 1. reliability of learning slope: odd vs even training sessions (Spearman-Brown)
rows = []
for s, g in beh[beh.sess >= 2].groupby('subj'):
    g = g.sort_values('sess'); x = g.sess.values.astype(float); y = g.pvc_mean.values
    if len(g) < 6: continue
    o, e = np.arange(len(g)) % 2 == 0, np.arange(len(g)) % 2 == 1
    sl = lambda yy, xx: np.polyfit(xx[~np.isnan(yy)], yy[~np.isnan(yy)], 1)[0]
    rows.append((sl(y[o], x[o]), sl(y[e], x[e])))
R = np.array(rows); r = np.corrcoef(R.T)[0, 1]
print(f'slope split-half (odd/even sessions) n={len(R)} r={r:.2f}, Spearman-Brown={2*r/(1+r):.2f}')
# 2. reliability of session-1 alpha: odd vs even trials
pr = {}; res = []
import glob
for s in sorted(beh[beh.sess == 1].subj.unique()):
    z = np.load(f"{ROOT}/feats/S{s}_Session_1.npz", allow_pickle=True); lab = [str(l) for l in z['labels']]
    P = z['iti_car'].astype(float); ok = (z['tab_artifact'] == 0) & ~np.isnan(P).any((1, 2)); P = P[ok]
    idx = [lab.index(c) for c in a.ROI['frontal']]; pidx = [lab.index(c) for c in a.ROI['posterior']]
    f = lambda Q, ii: np.mean(np.log10(Q[:, ii, 8:13].mean(-1).mean(0)))
    res.append((f(P[::2], idx), f(P[1::2], idx), f(P, idx), f(P, pidx)))
R = np.array(res); r = np.corrcoef(R[:, 0], R[:, 1])[0, 1]
print(f'frontal alpha split-half trials r={r:.2f}, SB={2*r/(1+r):.2f}; mean frontal log alpha={R[:,2].mean():.2f}, posterior={R[:,3].mean():.2f}, frontal-posterior corr={np.corrcoef(R[:,2],R[:,3])[0,1]:.2f}')
# 3. power: min detectable r at n=62, 80% power
n = 62; zc = stats.norm.ppf(.975) + stats.norm.ppf(.8); print('MDE r (80% power, n=62):', np.tanh(zc / np.sqrt(n - 3)))
# 4. group learning: mean slope test + session counts
D = pd.read_csv(f"{ROOT}/results/subject_table_primary.csv")
print('group slope mean %.2f pp/sess, t-test p=%.4g' % (D.slope.mean(), stats.ttest_1samp(D.slope, 0).pvalue), 'sessions per subj', D.n_sess.value_counts().to_dict())
print('mean PVC by session:\n', beh.groupby('sess')[['pvc_LR', 'pvc_UD', 'pvc_2D', 'pvc_mean']].mean().round(1))
print('MBSR vs control slope:', D.groupby('mbsr').slope.agg(['mean', 'std', 'count']).round(2).to_dict())
print('n subjects with <4 training sessions excluded:', 62 - len(D))
