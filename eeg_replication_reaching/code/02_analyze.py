"""Analysis per PREREG.md (EEG-VML reaching dataset). Run after 01_extract.py.
Outputs: results/*.csv|json|txt, figures/*.png
Usage: python 02_analyze.py            (full analysis; requires PREREG.md to exist)
       python 02_analyze.py beh        (behaviour-only: learning curves, outcome distributions, reliabilities; no EEG)"""
import os, sys, json, numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import beh as B

ROOT = B.ROOT
os.makedirs(f"{ROOT}/results", exist_ok=True); os.makedirs(f"{ROOT}/figures", exist_ok=True)
rng = np.random.default_rng(2012)
ROI = {'frontal': ['AF3', 'AF4', 'F3', 'F1', 'Fz', 'F2', 'F4'],
       'posterior': ['O1', 'O2', 'PO3', 'POz', 'PO4'],          # no Oz in this montage
       'mu': ['C3', 'Cz', 'C4'], 'Fz': ['Fz']}
BANDS = {'alpha': (8, 12), 'alpha713': (7, 13), 'delta': (1, 4)}
PRIMARY = 'slope_log12'

# ------------------------------------------------------------------ behaviour
T = B.all_trials()
T.to_csv(f"{ROOT}/results/trials.csv", index=False)
O = B.subject_outcomes(T).astype(float)
O.index.name = 'subject'
O.to_csv(f"{ROOT}/results/behaviour_subject.csv")
SUBS = list(O.index)


def sb(r): return 2 * r / (1 + r)


def behaviour_report():
    out = []
    pr = lambda *a: out.append(' '.join(str(x) for x in a))
    pr('n subjects', len(O))
    pr('valid (non-empty, <=10 s) trials per subject in trials 1-100: median', T[T.trial <= 100].groupby('subject').valid.sum().median(),
       'min', T[T.trial <= 100].groupby('subject').valid.sum().min())
    pr('trials retained after 3SD trim, blocks 1-2: mean', O.n_b12.mean().round(1), 'min', O.n_b12.min())
    pr('subject mean NARJ (trials 1-100), paper reports cluster ~ -7.75: median %.2f, range %.2f..%.2f' % (
        (-O.mean_perf12).median(), (-O.mean_perf12).min(), (-O.mean_perf12).max()))
    for c in ['slope_log12', 'slope_lin_b1', 'slope_lin12', 'slope_log_b1', 'gain12', 'slope_log_all_wdummy', 'gain_b5_b1',
              'weight_effect', 'weight_cost', 'weight_adapt_slope', 'baseline_perf', 'mean_perf12', 'exp_tau', 'exp_A']:
        v = O[c].dropna(); t = stats.ttest_1samp(v, 0)
        pr(f'{c:22s} mean {v.mean():+.4f} sd {v.std():.4f} median {v.median():+.4f} t={t.statistic:.2f} p={t.pvalue:.3g} n={len(v)}')
    r = O[['slope_log12_odd', 'slope_log12_even']].corr().iloc[0, 1]
    pr(f'split-half (odd/even trials) reliability of primary slope: r={r:.2f}, Spearman-Brown={sb(r):.2f}')
    pr('corr(baseline_perf, slope_log12) r=%.2f' % O[['baseline_perf', 'slope_log12']].corr().iloc[0, 1])
    pr('corr(slope_log12, slope_lin_b1) r=%.2f; corr(slope_log12, gain12) r=%.2f' % (
        O[['slope_log12', 'slope_lin_b1']].corr().iloc[0, 1], O[['slope_log12', 'gain12']].corr().iloc[0, 1]))
    txt = '\n'.join(out); print(txt); open(f"{ROOT}/results/behaviour_stdout.txt", 'w').write(txt + '\n')
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.2))
    G = T[T.ok_all].groupby('trial').perf
    md, q1, q3 = G.median(), G.quantile(.25), G.quantile(.75)
    ax[0].fill_between(md.index, q1, q3, alpha=.3); ax[0].plot(md.index, md, 'k-', lw=1)
    for b in (50, 100, 150, 200): ax[0].axvline(b + .5, color='gray', ls=':')
    ax[0].axvspan(100.5, 200.5, color='orange', alpha=.1, label='1 kg wrist weight')
    ax[0].set(xlabel='trial', ylabel='performance = -ln NARJ (higher = smoother)', title='Group median (IQR) per trial'); ax[0].legend()
    ax[1].hist(O[PRIMARY], 15); ax[1].axvline(0, color='k'); ax[1].set(xlabel='slope of perf on ln(trial), trials 1-100', title='Primary outcome distribution')
    ax[2].scatter(O.slope_log12_odd, O.slope_log12_even); ax[2].set(xlabel='slope (odd trials)', ylabel='slope (even trials)', title=f'Split-half r={r:.2f}')
    plt.tight_layout(); plt.savefig(f"{ROOT}/figures/learning_curves.png", dpi=130); plt.close()


if len(sys.argv) > 1 and sys.argv[1] == 'beh':
    behaviour_report(); sys.exit()
assert os.path.exists(f"{ROOT}/PREREG.md"), 'write PREREG.md first'
behaviour_report()

# ------------------------------------------------------------------ EEG predictors
LAB = None


def load(s):
    global LAB
    z = np.load(f"{ROOT}/feats/{s}.npz", allow_pickle=True)
    LAB = [str(l) for l in z['labels']]
    return z


def bandlog(P, f, lo, hi):            # P: ch x freq -> per-channel log10 mean band power
    m = (f >= lo) & (f <= hi)
    return np.log10(P[:, m].mean(-1))


def rob(x): m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)); return (x - m) / s


def rest_pred(z, key='restpre_car_mean'):
    f, bad = z['f_rest'], z['bad']
    out = {}
    for b, (lo, hi) in BANDS.items():
        ch = bandlog(z[key].astype(float), f, lo, hi); ch[bad] = np.nan; out[b] = ch
    return out


def tb_pred(z, trials=slice(0, 50), ref='car'):
    """Trial-baseline (5 s blank-screen 'do nothing' phase) PSD, block-1 trials; robust trial rejection as in Stieger code."""
    P = z[f'tb_{ref}'][trials].astype(float); f = z['f_tb']; bad = z['bad']
    ok = ~np.isnan(P).any((1, 2))
    P = P[ok]
    lb = np.log10(P[:, ~bad, 1:46].mean(-1)).mean(1)
    P = P[np.abs(rob(lb)) < 3]
    out = {'n_trials': len(P)}
    for b, (lo, hi) in BANDS.items():
        ch = bandlog(P.mean(0), f, lo, hi); ch[bad] = np.nan; out[b] = ch
    return out


def roi(chvals, name):
    return np.nanmean(chvals[[LAB.index(c) for c in ROI[name]]])


P = {}
for s in SUBS:
    z = load(s)
    P[s] = dict(rest=rest_pred(z), rest_raw=rest_pred(z, 'restpre_raw_mean'), post=rest_pred(z, 'restpost_car_mean'),
                rest_odd=rest_pred(z, 'restpre_car_odd'), rest_even=rest_pred(z, 'restpre_car_even'),
                tb=tb_pred(z), info=json.loads(str(z['info'])), n_bad=int(z['bad'].sum()), n_win_ok=int(z['restpre_n_win_ok']),
                bad_frontal=[c for c in ROI['frontal'] if z['bad'][LAB.index(c)]])

D = O.copy()
for src in ('rest', 'rest_raw', 'post', 'tb', 'rest_odd', 'rest_even'):
    for r_ in ROI:
        for b in BANDS:
            D[f'{src}_{r_}_{b}'] = [roi(P[s][src][b], r_) for s in SUBS]
D['age'] = [float(P[s]['info']['age']) for s in SUBS]
D['n_bad'] = [P[s]['n_bad'] for s in SUBS]
D['n_tb_trials'] = [P[s]['tb']['n_trials'] for s in SUBS]
D['n_rest_win_ok'] = [P[s]['n_win_ok'] for s in SUBS]
D.to_csv(f"{ROOT}/results/subject_table_full.csv")


# ------------------------------------------------------------------ stats helpers
def boot_ci(x, y, n=10000):
    idx = rng.integers(0, len(x), (n, len(x)))
    xs, ys = x[idx], y[idx]
    xs = xs - xs.mean(1, keepdims=True); ys = ys - ys.mean(1, keepdims=True)
    v = (xs * ys).sum(1) / np.sqrt((xs ** 2).sum(1) * (ys ** 2).sum(1))
    return np.nanpercentile(v, [2.5, 97.5])


def corr_row(x, y, label):
    x, y = np.asarray(x, float), np.asarray(y, float); m = ~(np.isnan(x) | np.isnan(y)); x, y = x[m], y[m]
    r, p = stats.pearsonr(x, y); rs, ps = stats.spearmanr(x, y); ci = boot_ci(x, y)
    return dict(analysis=label, n=len(x), r=r, p=p, ci_lo=ci[0], ci_hi=ci[1], rho=rs, p_rho=ps)


def ols(df, y, xs):
    d = df.dropna(subset=xs + [y]).astype(float)
    X = sm.add_constant((d[xs] - d[xs].mean()) / d[xs].std()); Y = (d[y] - d[y].mean()) / d[y].std()
    return sm.OLS(Y, X).fit()


out = []
prim = corr_row(D['rest_frontal_alpha'], D[PRIMARY], 'PRIMARY frontal alpha 8-12 (pre-rest, CAR) vs slope perf~ln(trial), trials 1-100')
out.append(prim)
# exploratory: other ROIs/bands (pre-rest)
for r_ in ROI:
    for b in BANDS:
        if r_ == 'frontal' and b == 'alpha': continue
        out.append(corr_row(D[f'rest_{r_}_{b}'], D[PRIMARY], f'EXPL pre-rest {r_} {b} vs primary slope'))
# alternative EEG sources
for src, nm in (('tb', 'block-1 trial-baseline (task)'), ('rest_raw', 'pre-rest raw reference (TPP9h)'), ('post', 'post-rest (AFTER learning; not a predictor, descriptive)')):
    for r_, b in (('frontal', 'alpha'), ('frontal', 'delta'), ('posterior', 'alpha'), ('mu', 'alpha')):
        out.append(corr_row(D[f'{src}_{r_}_{b}'], D[PRIMARY], f'EXPL {nm} {r_} {b} vs primary slope'))
# alternative outcomes
ALT = {'slope_lin_b1': 'linear slope block 1', 'slope_log_b1': 'ln-trial slope block 1', 'slope_lin12': 'linear slope trials 1-100',
       'gain12': 'gain (trials 81-100 minus 1-10)', 'exp_A': 'exponential amplitude', 'exp_tau': 'exponential time constant (trials)',
       'slope_log_all_wdummy': 'ln-trial slope all 250 trials + weight dummy', 'slope_lin_all_wdummy': 'linear slope all 250 + weight dummy',
       'gain_b5_b1': 'block5 minus block1 mean', 'weight_cost': 'weight cost (first10 of block3 - last10 of block2)',
       'weight_adapt_slope': 'ln-trial slope within weighted blocks 3-4', 'weight_effect': 'weight dummy coefficient',
       'washout_cost': 'washout cost (first10 b5 - last10 b4)', 'mean_perf12': 'MEAN performance trials 1-100 (paper\'s skill measure)',
       'baseline_perf': 'baseline perf (trials 1-10)'}
for k, nm in ALT.items():
    out.append(corr_row(D['rest_frontal_alpha'], D[k], f'EXPL frontal alpha (pre-rest) vs {nm}'))
    out.append(corr_row(D['rest_frontal_delta'], D[k], f'EXPL frontal delta (pre-rest) vs {nm}'))
for k in ('slope_lin_b1', 'gain12', 'slope_log_all_wdummy', 'gain_b5_b1', 'weight_adapt_slope', 'mean_perf12'):
    out.append(corr_row(D['tb_frontal_alpha'], D[k], f'EXPL frontal alpha (block-1 trial baseline) vs {ALT[k]}'))
    out.append(corr_row(D['rest_posterior_alpha'], D[k], f'EXPL posterior alpha (pre-rest) vs {ALT[k]}'))
out.append(corr_row(D['baseline_perf'], D[PRIMARY], 'baseline perf vs primary slope'))
# robustness: robust-z outlier exclusion (paper-style, |z|>3 on predictor or slope)
m = (np.abs(rob(D['rest_frontal_alpha'])) < 3) & (np.abs(rob(D[PRIMARY])) < 3)
out.append(corr_row(D.loc[m, 'rest_frontal_alpha'], D.loc[m, PRIMARY], f'SENS primary after robust |z|<3 exclusion (n={int(m.sum())})'))
R = pd.DataFrame(out); R.to_csv(f"{ROOT}/results/correlations.csv", index=False)
pd.set_option('display.width', 250, 'display.max_colwidth', 110); print(R.round(3).to_string())

reg = {}
for name, xs in (('alpha', ['rest_frontal_alpha']), ('alpha+baseline', ['rest_frontal_alpha', 'baseline_perf']),
                 ('alpha+baseline+age', ['rest_frontal_alpha', 'baseline_perf', 'age']),
                 ('delta+baseline', ['rest_frontal_delta', 'baseline_perf']),
                 ('alpha+delta+baseline', ['rest_frontal_alpha', 'rest_frontal_delta', 'baseline_perf']),
                 ('tb_alpha+baseline', ['tb_frontal_alpha', 'baseline_perf'])):
    f = ols(D, PRIMARY, xs)
    reg[name] = dict(n=int(f.nobs), r2=f.rsquared, beta=f.params.round(4).to_dict(), p=f.pvalues.round(4).to_dict(),
                     ci=dict(zip(f.params.index, f.conf_int().round(3).values.tolist())))
    print(name, reg[name])
json.dump(reg, open(f"{ROOT}/results/regressions.json", 'w'), indent=1, default=float)

# ------------------------------------------------------------------ channel maps (pre-rest CAR) with BH-FDR + max-r permutation
def bh(p):
    p = np.asarray(p); q = np.full(len(p), np.nan); v = ~np.isnan(p); pv = p[v]; o = np.argsort(pv)
    qq = np.minimum.accumulate((pv[o] * len(pv) / (np.arange(len(pv)) + 1))[::-1])[::-1]
    t = np.empty(len(pv)); t[o] = np.minimum(qq, 1); q[v] = t; return q


CM = {}
y = D[PRIMARY].values
for b in ('alpha', 'delta'):
    A = np.array([P[s]['rest'][b] for s in SUBS]); nch = A.shape[1]
    rr, pp = np.full(nch, np.nan), np.full(nch, np.nan)
    for c in range(nch):
        mm = ~np.isnan(A[:, c])
        if mm.sum() > 10: rr[c], pp[c] = stats.pearsonr(A[mm, c], y[mm])
    q = bh(pp)
    Af = np.where(np.isnan(A), np.nanmean(A, 0), A); Z = (Af - Af.mean(0)) / Af.std(0)
    mx = np.array([np.max(np.abs((Z * ((lambda yp: (yp - yp.mean()) / yp.std())(rng.permutation(y)))[:, None]).mean(0))) for _ in range(5000)])
    pmax = [np.mean(mx >= abs(r)) if not np.isnan(r) else np.nan for r in rr]
    CM[b] = pd.DataFrame(dict(ch=LAB, r=rr, p=pp, q_fdr=q, p_maxperm=pmax)); CM[b].to_csv(f"{ROOT}/results/chanmap_{b}.csv", index=False)
    print(b, 'chanmap: max |r| %.3f at %s, min p %.4f, min q %.3f, min p_maxperm %.3f' % (
        np.nanmax(np.abs(rr)), LAB[int(np.nanargmax(np.abs(rr)))], np.nanmin(pp), np.nanmin(q), np.nanmin(pmax)))

# ------------------------------------------------------------------ reliability, power, sanity
chk = []
pr = lambda *a: (chk.append(' '.join(str(x) for x in a)), print(*a))
r = D[['rest_odd_frontal_alpha', 'rest_even_frontal_alpha']].corr().iloc[0, 1]
pr(f'pre-rest frontal alpha split-half (odd/even 2-s windows) r={r:.3f}, SB={sb(r):.3f}')
r = D[['rest_frontal_alpha', 'post_frontal_alpha']].corr().iloc[0, 1]
pr(f'pre vs post rest frontal alpha (test-retest across ~1 h of task) r={r:.3f}; mean change post-pre {np.mean(D.post_frontal_alpha - D.rest_frontal_alpha):+.3f} log10 units, Wilcoxon p={stats.wilcoxon(D.post_frontal_alpha - D.rest_frontal_alpha).pvalue:.3g}')
r = D[['rest_frontal_alpha', 'tb_frontal_alpha']].corr().iloc[0, 1]
pr(f'pre-rest vs block-1 trial-baseline frontal alpha r={r:.3f}')
r = D[['slope_log12_odd', 'slope_log12_even']].corr().iloc[0, 1]
pr(f'primary slope split-half (odd/even trials) r={r:.3f}, SB={sb(r):.3f}')
n = int(prim['n'])
for rho in (.5, .3):
    pw = 1 - stats.norm.cdf(stats.norm.ppf(.975) - np.arctanh(rho) * np.sqrt(n - 3)) + stats.norm.cdf(-stats.norm.ppf(.975) - np.arctanh(rho) * np.sqrt(n - 3))
    pr(f'power (two-sided .05) to detect r={rho} at n={n}: {pw:.2f}')
zc = stats.norm.ppf(.975) + stats.norm.ppf(.8); pr(f'min detectable |r| at 80% power, n={n}: {np.tanh(zc / np.sqrt(n - 3)):.2f}')
pr(f'mean log10 alpha frontal {D.rest_frontal_alpha.mean():.3f}, posterior {D.rest_posterior_alpha.mean():.3f}; frontal-posterior r={D[["rest_frontal_alpha","rest_posterior_alpha"]].corr().iloc[0,1]:.2f}')
pr('bad channels per subject: median', D.n_bad.median(), 'max', D.n_bad.max(), '; subjects with any frontal-ROI channel bad:', {s: P[s]['bad_frontal'] for s in SUBS if P[s]['bad_frontal']})
pr('clean rest windows (of 299): median', D.n_rest_win_ok.median(), 'min', D.n_rest_win_ok.min(), '; block-1 trial-baseline trials used: median', D.n_tb_trials.median(), 'min', D.n_tb_trials.min())
open(f"{ROOT}/results/checks_stdout.txt", 'w').write('\n'.join(chk) + '\n')

# ------------------------------------------------------------------ COMMON_SPEC subject table
ST = pd.DataFrame(dict(dataset='EEG-VML (Ozdenizci et al. 2019; Zenodo 1434949)', subject=SUBS, n_units=D.n_b12.astype(int).values,
                       unit_type='attempt', slope=D[PRIMARY].values,
                       slope_z=((D[PRIMARY] - D[PRIMARY].mean()) / D[PRIMARY].std()).values,
                       baseline_perf=D.baseline_perf.values, mean_perf=D.mean_perf12.values,
                       frontal_alpha=D.rest_frontal_alpha.values, frontal_alpha713=D.rest_frontal_alpha713.values,
                       frontal_delta=D.rest_frontal_delta.values, posterior_alpha=D.rest_posterior_alpha.values,
                       mu_alpha=D.rest_mu_alpha.values, eeg_source='rest', group='none (all: 1 kg weight in blocks 3-4)',
                       notes=['slope = OLS slope of -ln(NARJ) on ln(trial), trials 1-100 (blocks 1-2, unweighted), 3SD-trimmed; '
                              'perf = -ln NARJ (higher=smoother); rest = 5-min eyes-open pre-experiment; CAR' +
                              (f'; frontal bad ch excluded: {",".join(P[s]["bad_frontal"])}' if P[s]['bad_frontal'] else '') for s in SUBS]))
for c in ('slope_lin_b1', 'slope_lin12', 'gain12', 'slope_log_all_wdummy', 'gain_b5_b1', 'weight_cost', 'weight_adapt_slope', 'age'):
    ST[c] = D[c].values
ST['tb_frontal_alpha'] = D.tb_frontal_alpha.values
ST.to_csv(f"{ROOT}/results/subject_table.csv", index=False)

# ------------------------------------------------------------------ figures
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, mne
fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
x_, y_ = D.rest_frontal_alpha.values, D[PRIMARY].values
ax[0].scatter(x_, y_); b_, a_ = np.polyfit(x_, y_, 1); xx = np.linspace(x_.min(), x_.max(), 10); ax[0].plot(xx, a_ + b_ * xx, 'k-')
ax[0].set(xlabel='pre-rest frontal log10 alpha (8-12 Hz, CAR)', ylabel='slope of -lnNARJ on ln(trial), trials 1-100',
          title=f"PRIMARY: r={prim['r']:.2f} [{prim['ci_lo']:.2f},{prim['ci_hi']:.2f}] p={prim['p']:.3f}, n={prim['n']}")
ax[1].scatter(D.tb_frontal_alpha, y_); ax[1].set(xlabel='block-1 trial-baseline frontal log10 alpha', ylabel='slope', title='Exploratory: task-EEG source')
ax[2].scatter(D.baseline_perf, y_); ax[2].set(xlabel='baseline perf (trials 1-10)', ylabel='slope', title='Baseline performance vs slope')
plt.tight_layout(); plt.savefig(f"{ROOT}/figures/primary_scatter.png", dpi=130); plt.close()
try:
    mont = mne.channels.make_standard_montage('standard_1005'); pos = {k.upper(): v for k, v in mont.get_positions()['ch_pos'].items()}
    nm = [l.split('/')[0].upper() for l in LAB]; keep = [i for i, c in enumerate(nm) if c in pos]
    xy = np.array([pos[nm[i]][:2] for i in keep])
    fig, ax = plt.subplots(1, 2, figsize=(9, 4.5))
    for a, b in zip(ax, ('alpha', 'delta')):
        rv = np.nan_to_num(CM[b].r.values)[keep]
        im, _ = mne.viz.plot_topomap(rv, xy, axes=a, show=False, vlim=(-.5, .5), cmap='RdBu_r', sensors=True)
        a.set_title(f'pre-rest {b}: r(log power, slope)\nFDR-sig ch={int((CM[b].q_fdr < .05).sum())}')
    fig.colorbar(im, ax=ax, shrink=.7, label='Pearson r'); plt.savefig(f"{ROOT}/figures/channel_map.png", dpi=130); plt.close()
except Exception as e:
    print('topomap failed', e)
# grand-average pre-rest spectra
z = load(SUBS[0]); f = z['f_rest']
S = np.array([np.log10(np.nanmean(np.where(load(s)['bad'][:, None], np.nan, load(s)['restpre_car_mean'].astype(float))[[LAB.index(c) for c in ROI['frontal']]], 0)) for s in SUBS])
plt.figure(figsize=(6, 4)); plt.plot(f, S.T, color='gray', lw=.5); plt.plot(f, S.mean(0), 'k', lw=2); plt.axvspan(8, 12, alpha=.2)
plt.xlabel('Hz'); plt.ylabel('log10 power (uV^2/Hz)'); plt.title('Pre-experiment rest (eyes open), frontal ROI, CAR'); plt.xlim(0.5, 45)
plt.tight_layout(); plt.savefig(f"{ROOT}/figures/rest_spectra.png", dpi=130); plt.close()
print('done')
