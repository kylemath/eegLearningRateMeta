"""Analysis per PREREG.md. Run after 01_extract.py. Outputs: results/*.csv|json, figures/*.png"""
import glob, json, os, re, sys, numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(f"{ROOT}/results", exist_ok=True); os.makedirs(f"{ROOT}/figures", exist_ok=True)
rng = np.random.default_rng(2012)
LAB = None
ROI = {'frontal': ['AF3', 'AF4', 'F3', 'F1', 'FZ', 'F2', 'F4'],
       'posterior': ['PO3', 'POZ', 'PO4', 'O1', 'OZ', 'O2', 'PZ'],
       'mu': ['C3', 'C1', 'CZ', 'C2', 'C4', 'CP3', 'CPZ', 'CP4'], 'FZ': ['FZ']}
BANDS = {'alpha': (8, 12), 'alpha713': (7, 13), 'delta': (1, 3)}

# ---------- 1. behaviour table ----------
rows, meta = [], {}
for f in sorted(glob.glob(f"{ROOT}/feats/S*_Session_*.npz")):
    s, k = map(int, re.findall(r'S(\d+)_Session_(\d+)', f)[0])
    z = np.load(f, allow_pickle=True)
    t, r, art = z['tab_tasknumber'], z['tab_result'], z['tab_artifact']
    ok = art == 0
    d = dict(subj=s, sess=k, n_art=int((~ok).sum()))
    for task, nm in ((1, 'LR'), (2, 'UD'), (3, '2D')):
        m = (t == task) & ok
        h, mi = np.sum(r[m] == 1), np.sum(r[m] == 0)
        d[f'pvc_{nm}'] = 100 * h / (h + mi) if h + mi >= 10 else np.nan
        d[f'to_{nm}'] = np.mean(np.isnan(r[(t == task)]))
    rows.append(d)
    if s not in meta or k == 1: meta[s] = json.loads(str(z['meta']))
beh = pd.DataFrame(rows)
beh['pvc_mean'] = beh[['pvc_LR', 'pvc_UD', 'pvc_2D']].mean(axis=1, skipna=False)
beh.to_csv(f"{ROOT}/results/session_pvc.csv", index=False)

# ---------- 2. session-1 predictors ----------
def band(P, lo, hi): return P[..., lo:hi + 1].mean(-1)
def robz(x): m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)); return (x - m) / s
def predictors(s, win, ref):
    z = np.load(f"{ROOT}/feats/S{s}_Session_1.npz", allow_pickle=True)
    global LAB; LAB = [str(l) for l in z['labels']]
    P = z[f'{win}_{ref}'].astype(float)          # trials x ch x 41
    ok = (z['tab_artifact'] == 0) & ~np.isnan(P).any((1, 2))
    P = P[ok]
    badch = np.zeros(62, bool)
    for c in np.atleast_1d(z['noisechan']):
        if 1 <= c <= 62: badch[c - 1] = True
    lb = np.log10(P[:, :, 1:41].mean(-1))          # trials x ch
    badch |= robz(np.median(lb, 0)) > 3
    trial_ok = np.abs(robz(lb[:, ~badch].mean(1))) < 3
    P = P[trial_ok]
    out = {'n_trials': int(trial_ok.sum()), 'n_badch': int(badch.sum())}
    for b, (lo, hi) in BANDS.items():
        ch = np.log10(band(P.mean(0), lo, hi))   # per channel log of trial-mean power
        ch[badch] = np.nan
        out[b] = ch
    return out

def build(win='iti', ref='car'):
    pr = {s: predictors(s, win, ref) for s in sorted(beh[beh.sess == 1].subj.unique())}
    return pr

# ---------- 3. outcomes ----------
def slope(y, x):
    m = ~np.isnan(y)
    if m.sum() < 4: return np.nan
    return np.polyfit(x[m], y[m], 1)[0]
def outcomes(col='pvc_mean', first=2):
    res = {}
    for s, g in beh.groupby('subj'):
        g = g.sort_values('sess'); tr = g[g.sess >= first]
        if (g.sess == 1).sum() == 0: continue
        y, x = tr[col].values, tr.sess.values.astype(float)
        base = g[g.sess == 1][col].values[0]
        if np.sum(~np.isnan(y)) < 4: continue
        yy = y[~np.isnan(y)]
        res[s] = dict(slope=slope(y, x), logslope=slope(y, np.log(x - first + 1)), diff=yy[-2:].mean() - yy[:2].mean(),
                      base=base, n_sess=int(len(yy)), mean_train=yy.mean())
    return pd.DataFrame(res).T

# ---------- stats helpers ----------
def boot_ci(x, y, fn, n=10000):
    idx = rng.integers(0, len(x), (n, len(x)))
    v = np.array([fn(x[i], y[i]) for i in idx])
    return np.percentile(v, [2.5, 97.5])
pear = lambda a, b: stats.pearsonr(a, b)[0]
spea = lambda a, b: stats.spearmanr(a, b)[0]
def corr_row(x, y, label):
    x, y = np.asarray(x, float), np.asarray(y, float); m = ~(np.isnan(x) | np.isnan(y)); x, y = x[m], y[m]
    r, p = stats.pearsonr(x, y); rs, ps = stats.spearmanr(x, y); ci = boot_ci(x, y, pear, 5000)
    return dict(analysis=label, n=len(x), r=r, p=p, ci_lo=ci[0], ci_hi=ci[1], rho=rs, p_rho=ps)
def ols(df, y, xs):
    X = sm.add_constant((df[xs] - df[xs].mean()) / df[xs].std()); Y = (df[y] - df[y].mean()) / df[y].std()
    f = sm.OLS(Y, X, missing='drop').fit(); return f

if __name__ == '__main__':
    pr = build('iti', 'car')
    O = outcomes('pvc_mean', 2)
    subs = [s for s in O.index if s in pr]
    def table(prd, O):
        d = O.loc[subs].astype(float).copy()
        for roi, chs in ROI.items():
            idx = [LAB.index(c) for c in chs]
            for b in BANDS: d[f'{roi}_{b}'] = [np.nanmean(prd[s][b][idx]) for s in d.index]
        d['mbsr'] = [meta[s].get('MBSRsubject') for s in d.index]; d['age'] = [meta[s].get('age') for s in d.index]
        return d
    D = table(pr, O); D.to_csv(f"{ROOT}/results/subject_table_primary.csv")
    out = []
    # PRIMARY
    prim = corr_row(D['frontal_alpha'], D['slope'], 'PRIMARY frontal alpha (ITI,CAR) vs PVC slope sess2-N, mean-of-3-tasks')
    out.append(prim)
    # exploratory: other ROIs/bands
    for roi in ROI:
        for b in ('alpha', 'delta'):
            if roi == 'frontal' and b == 'alpha': continue
            out.append(corr_row(D[f'{roi}_{b}'], D['slope'], f'EXPL {roi} {b} vs slope'))
    # alt outcomes
    for oc in ('logslope', 'diff'):
        out.append(corr_row(D['frontal_alpha'], D[oc], f'EXPL frontal alpha vs {oc}'))
        out.append(corr_row(D['frontal_delta'], D[oc], f'EXPL frontal delta vs {oc}'))
    O1 = outcomes('pvc_mean', 1); D1 = table(pr, O1.loc[[s for s in O1.index if s in pr]]) if False else None
    for first in (1,):
        Oa = outcomes('pvc_mean', first); sa = [s for s in Oa.index if s in pr]
        Da = Oa.loc[sa].astype(float); Da['frontal_alpha'] = [np.nanmean([pr[s]['alpha'][LAB.index(c)] for c in ROI['frontal']]) for s in sa]
        out.append(corr_row(Da['frontal_alpha'], Da['slope'], 'SENS frontal alpha vs slope over sessions 1..N'))
    # per task
    for nm in ('LR', 'UD', '2D'):
        Ot = outcomes(f'pvc_{nm}', 2); st = [s for s in Ot.index if s in pr]
        fa = [np.nanmean([pr[s]['alpha'][LAB.index(c)] for c in ROI['frontal']]) for s in st]
        fd = [np.nanmean([pr[s]['delta'][LAB.index(c)] for c in ROI['frontal']]) for s in st]
        out.append(corr_row(fa, Ot.loc[st, 'slope'].astype(float), f'EXPL frontal alpha vs slope task {nm}'))
        out.append(corr_row(fd, Ot.loc[st, 'slope'].astype(float), f'EXPL frontal delta vs slope task {nm}'))
    # alternative predictor windows/refs
    for win, ref in (('tgt', 'car'), ('iti', 'raw'), ('tgt', 'raw')):
        p2 = build(win, ref); D2 = table(p2, O)
        out.append(corr_row(D2['frontal_alpha'], D2['slope'], f'SENS frontal alpha window={win} ref={ref}'))
        out.append(corr_row(D2['frontal_delta'], D2['slope'], f'EXPL frontal delta window={win} ref={ref}'))
        out.append(corr_row(D2['FZ_alpha'], D2['slope'], f'SENS FZ alpha window={win} ref={ref}'))
    out.append(corr_row(D['frontal_alpha713'], D['slope'], 'SENS frontal alpha 7-13Hz'))
    out.append(corr_row(D['FZ_alpha'], D['slope'], 'SENS FZ alpha (ITI,CAR)'))
    # baseline relationships
    out.append(corr_row(D['base'], D['slope'], 'baseline PVC (sess1) vs slope'))
    out.append(corr_row(D['frontal_alpha'], D['base'], 'frontal alpha vs baseline PVC'))
    out.append(corr_row(D['frontal_alpha'], D['mean_train'], 'frontal alpha vs mean training PVC'))
    # control-for-sub-group
    for g, nm in ((1, 'MBSR'), (0, 'control')):
        d = D[D.mbsr == g]; out.append(corr_row(d['frontal_alpha'], d['slope'], f'EXPL frontal alpha vs slope, {nm} only'))
    R = pd.DataFrame(out); R.to_csv(f"{ROOT}/results/correlations.csv", index=False)
    pd.set_option('display.width', 250, 'display.max_colwidth', 90); print(R.round(3).to_string())
    # regressions
    reg = {}
    for name, xs in (('alpha', ['frontal_alpha']), ('alpha+base', ['frontal_alpha', 'base']),
                     ('alpha+base+mbsr+age', ['frontal_alpha', 'base', 'mbsr', 'age']),
                     ('delta+base', ['frontal_delta', 'base']), ('alpha+delta+base', ['frontal_alpha', 'frontal_delta', 'base'])):
        dd = D.dropna(subset=xs + ['slope']).astype(float); f = ols(dd, 'slope', xs)
        reg[name] = dict(n=int(f.nobs), r2=f.rsquared, beta=f.params.round(3).to_dict(), p=f.pvalues.round(4).to_dict(), ci=f.conf_int().round(3).values.tolist())
        print(name, reg[name])
    json.dump(reg, open(f"{ROOT}/results/regressions.json", 'w'), indent=1, default=float)
    # channel map (alpha & delta, ITI/CAR), FDR + permutation max-r
    CM = {}
    for b in ('alpha', 'delta'):
        A = np.array([pr[s][b] for s in D.index]); y = D['slope'].values
        rr, pp = np.full(62, np.nan), np.full(62, np.nan)
        for c in range(62):
            m = ~np.isnan(A[:, c])
            if m.sum() > 10: rr[c], pp[c] = stats.pearsonr(A[m, c], y[m])
        v = ~np.isnan(pp); q = np.full(62, np.nan); order = np.argsort(pp[v]); pv = pp[v][order]
        qv = np.minimum.accumulate((pv * v.sum() / (np.arange(len(pv)) + 1))[::-1])[::-1]; tmp = np.empty(len(pv)); tmp[order] = np.minimum(qv, 1); q[v] = tmp
        mx = []
        Af = np.where(np.isnan(A), np.nanmean(A, 0), A)
        for _ in range(5000):
            yp = rng.permutation(y); Z = (Af - Af.mean(0)) / Af.std(0); mx.append(np.max(np.abs((Z * ((yp - yp.mean()) / yp.std())[:, None]).mean(0))))
        pmax = [np.mean(np.array(mx) >= abs(r)) if not np.isnan(r) else np.nan for r in rr]
        CM[b] = pd.DataFrame(dict(ch=LAB, r=rr, p=pp, q_fdr=q, p_maxperm=pmax)); CM[b].to_csv(f"{ROOT}/results/chanmap_{b}.csv", index=False)
        print(b, 'min q', np.nanmin(q), 'min p_maxperm', np.nanmin(pmax), 'max |r|', np.nanmax(np.abs(rr)))
    # ---- figures ----
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, mne
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    ax[0].scatter(D.frontal_alpha, D.slope, c=D.mbsr.astype(float), cmap='coolwarm'); ax[0].set(xlabel='Session-1 frontal log10 alpha (ITI)', ylabel='PVC slope, sessions 2..N (pp/session)',
        title=f"PRIMARY: r={prim['r']:.2f} [{prim['ci_lo']:.2f},{prim['ci_hi']:.2f}] p={prim['p']:.3f}, n={prim['n']}")
    b_, a_ = np.polyfit(D.frontal_alpha, D.slope, 1); xx = np.linspace(D.frontal_alpha.min(), D.frontal_alpha.max(), 10); ax[0].plot(xx, a_ + b_ * xx, 'k-')
    ax[1].scatter(D.frontal_delta, D.slope, c=D.mbsr.astype(float), cmap='coolwarm'); ax[1].set(xlabel='Session-1 frontal log10 delta', ylabel='slope', title='Exploratory: delta')
    ax[2].scatter(D.base, D.slope); ax[2].set(xlabel='Session-1 PVC (%)', ylabel='slope', title='Baseline performance vs slope')
    plt.tight_layout(); plt.savefig(f"{ROOT}/figures/primary_scatter.png", dpi=130); plt.close()
    try:
        mont = mne.channels.make_standard_montage('standard_1005'); pos = mont.get_positions()['ch_pos']
        up = {k.upper(): v for k, v in pos.items()}; keep = [i for i,c in enumerate(LAB) if c in up]; xy = np.array([up[LAB[i]][:2] for i in keep])
        info = mne.create_info(LAB, 1000, 'eeg'); 
        fig, ax = plt.subplots(1, 2, figsize=(9, 4.5))
        for a, b in zip(ax, ('alpha', 'delta')):
            r = np.nan_to_num(CM[b].r.values)[keep]
            im, _ = mne.viz.plot_topomap(r, xy, axes=a, show=False, vlim=(-.5, .5), cmap='RdBu_r', sensors=True)
            sig = np.where(CM[b].q_fdr.values < .05)[0]
            a.set_title(f'{b}: r(log power, slope); FDR-sig ch={len(sig)}')
        fig.colorbar(im, ax=ax, shrink=.7, label='Pearson r'); plt.savefig(f"{ROOT}/figures/channel_map.png", dpi=130); plt.close()
    except Exception as e: print('topomap failed', e)
    # learning curves
    fig, ax = plt.subplots(1, 2, figsize=(11, 4)); g = beh.groupby('sess')
    for nm in ('pvc_LR', 'pvc_UD', 'pvc_2D', 'pvc_mean'): ax[0].errorbar(g[nm].mean().index, g[nm].mean(), g[nm].sem(), label=nm)
    ax[0].legend(); ax[0].set(xlabel='session', ylabel='PVC %', title='Group learning curves')
    ax[1].hist(D.slope, 20); ax[1].set(xlabel='slope (pp/session)', title=f'Slope distribution; mean={D.slope.mean():.2f}')
    plt.tight_layout(); plt.savefig(f"{ROOT}/figures/learning_curves.png", dpi=130)
    print('slope mean/sd', D.slope.mean(), D.slope.std(), 'n', len(D))
