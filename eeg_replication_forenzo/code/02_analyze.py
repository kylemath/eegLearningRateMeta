"""Analysis per PREREG.md (Forenzo 2023). Run after 01_extract.py. Outputs: results/*.csv|json, figures/*.png.
Predictor code = eeg_replication_stieger/code/02_analyze.py predictors() (same robust-z channel/trial rejection, trial-mean
power -> log10 -> band mean -> ROI mean)."""
import glob, json, os, re, sys, numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm, statsmodels.formula.api as smf
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(f"{ROOT}/results", exist_ok=True); os.makedirs(f"{ROOT}/figures", exist_ok=True)
rng = np.random.default_rng(2012)
ROI = {'frontal': ['AF3', 'AF4', 'F3', 'F1', 'FZ', 'F2', 'F4'],
       'posterior': ['PO3', 'POZ', 'PO4', 'O1', 'OZ', 'O2'],                       # COMMON_SPEC set
       'posteriorS': ['PO3', 'POZ', 'PO4', 'O1', 'OZ', 'O2', 'PZ'],                # Stieger set
       'mu': ['C3', 'CZ', 'C4'],                                                     # COMMON_SPEC set
       'muS': ['C3', 'C1', 'CZ', 'C2', 'C4', 'CP3', 'CPZ', 'CP4'], 'FZ': ['FZ']}     # Stieger set
BANDS = {'alpha': (8, 12), 'alpha713': (7, 13), 'delta': (1, 4), 'delta13': (1, 3)}
CONDS = [f'{a}_{t}' for a in ('LR', 'UD') for t in ('MI', 'OSA', 'MIOSA')] + [f'2D_{t}' for t in ('MI', 'OSA', 'MIOSA', 'MIOSA1', 'MIOSA2')]
FEAT = {}

def load(s):
    if s not in FEAT:
        z = np.load(f"{ROOT}/feats/Subject{s:02d}.npz", allow_pickle=True)
        d = {k: z[k] for k in z.files}; d['runinfo'] = json.loads(str(z['runinfo'])); d['noisechan'] = json.loads(str(z['noisechan']))
        for ri in d['runinfo']:
            ri['day'] = int(ri['session']) + (2 if ri['axis'] == '2D' else 0); ri['cond'] = f"{ri['axis']}_{ri['task']}"; ri['runno'] = int(ri['run'][1:])
        FEAT[s] = d
    return FEAT[s]
SUBJ = sorted(int(re.findall(r'Subject(\d+)', f)[0]) for f in glob.glob(f"{ROOT}/feats/Subject*.npz"))
LAB = [str(l) for l in load(SUBJ[0])['labels']]

# ---------- 1. behaviour ----------
rows = []
for s in SUBJ:
    d = load(s)
    for k, ri in enumerate(d['runinfo']):
        o = d['tab_outcome'][k]; o = o[~np.isnan(o)]
        rows.append(dict(subj=s, day=ri['day'], cond=ri['cond'], axis=ri['axis'], task=ri['task'], run=ri['runno'],
                         hits=int((o == 1).sum()), misses=int((o == -1).sum()), aborts=int((o == 0).sum()), n=len(o),
                         hits_odd=int((o[::2] == 1).sum()), miss_odd=int((o[::2] == -1).sum()),
                         hits_even=int((o[1::2] == 1).sum()), miss_even=int((o[1::2] == -1).sum())))
runs = pd.DataFrame(rows).sort_values(['subj', 'day', 'cond', 'run'])
runs['pvc'] = 100 * runs.hits / (runs.hits + runs.misses).replace(0, np.nan)
runs.to_csv(f"{ROOT}/results/run_table.csv", index=False)
def pvc(h, m, minn=10): return 100 * h / (h + m) if h + m >= minn else np.nan
cells = runs.groupby(['subj', 'cond', 'day']).agg(hits=('hits', 'sum'), misses=('misses', 'sum'), aborts=('aborts', 'sum'), nruns=('run', 'count'),
        ho=('hits_odd', 'sum'), mo=('miss_odd', 'sum'), he=('hits_even', 'sum'), me=('miss_even', 'sum')).reset_index()
cells['pvc'] = [pvc(h, m) for h, m in zip(cells.hits, cells.misses)]
cells['pvc_odd'] = [pvc(h, m, 5) for h, m in zip(cells.ho, cells.mo)]
cells['pvc_even'] = [pvc(h, m, 5) for h, m in zip(cells.he, cells.me)]
cells.to_csv(f"{ROOT}/results/cell_pvc.csv", index=False)

# ---------- 2. outcomes ----------
def fe_slope(g, y='pvc', x='day', mincells=4):
    """within-condition (condition fixed-effect) OLS slope of y on x for one subject"""
    g = g.dropna(subset=[y]); num = den = 0.0; nc = 0
    for c, gc in g.groupby('cond'):
        if len(gc) < 2: continue
        xx = gc[x].values.astype(float); yy = gc[y].values.astype(float)
        num += np.sum((xx - xx.mean()) * (yy - yy.mean())); den += np.sum((xx - xx.mean()) ** 2); nc += 1
    return num / den if (nc >= mincells and den > 0) else np.nan
def cond_slopes(g, y='pvc'):
    out = {}
    for c, gc in g.dropna(subset=[y]).groupby('cond'):
        if len(gc) >= 2: out[c] = np.polyfit(gc.day.values.astype(float), gc[y].values, 1)[0]
    return out
O = {}
for s, g in cells.groupby('subj'):
    g1 = g[g.day == 1]
    lastfirst = []; gains = []
    for c, gc in g.dropna(subset=['pvc']).groupby('cond'):
        if len(gc) >= 2:
            gc = gc.sort_values('day'); f, l = gc.pvc.iloc[0], gc.pvc.iloc[-1]; lastfirst.append(l - f)
            gains.append((l - f) / (100 - f) if f < 100 else np.nan)
    gl = g.copy(); gl['logday'] = np.log(gl.day)
    r = runs[runs.subj == s].copy()
    r['ridx'] = r.groupby('cond').cumcount() + 1           # run index within condition across days (sorted by day, run)
    O[s] = dict(slope=fe_slope(g), n_cells=int(g.pvc.notna().sum()),
                n_units=int(g.dropna(subset=['pvc']).day.nunique()),
                base=g1.pvc.mean(), mean_perf=g.pvc.mean(),
                slope_2D=fe_slope(g[g.day >= 3], mincells=3), slope_1D=fe_slope(g[g.day <= 2], mincells=3),
                slope_log=fe_slope(gl, x='logday'), lastfirst=np.nanmean(lastfirst) if lastfirst else np.nan,
                gain=np.nanmean(gains) if gains else np.nan,
                slope_run=fe_slope(r, x='ridx'),
                slope_odd=fe_slope(g, y='pvc_odd'), slope_even=fe_slope(g, y='pvc_even'),
                **{f'slope_{fam}': fe_slope(g[g.cond.str.endswith('_' + fam)], mincells=2) for fam in ('MI', 'OSA', 'MIOSA')},
                **{f'cs_{c}': v for c, v in cond_slopes(g).items()})
O = pd.DataFrame(O).T
cs_cols = [c for c in O.columns if c.startswith('cs_')]
Zc = (O[cs_cols] - O[cs_cols].mean()) / O[cs_cols].std()
O['slope_meanz'] = Zc.mean(axis=1)
# mixed model BLUP slopes
mm = cells.dropna(subset=['pvc']).copy(); mm['dayc'] = mm.day - 3
try:
    md = smf.mixedlm('pvc ~ C(cond) + dayc', mm, groups=mm['subj'], re_formula='~dayc').fit(reml=True, method='lbfgs')
    fixed = md.fe_params['dayc']; re = md.random_effects
    O['slope_blup'] = [fixed + re[s].iloc[1] if s in re else np.nan for s in O.index]
    MM = dict(fixed_day=float(fixed), p_day=float(md.pvalues['dayc']), re_cov=md.cov_re.values.tolist(), scale=float(md.scale), converged=bool(md.converged))
except Exception as e:
    O['slope_blup'] = np.nan; MM = dict(error=repr(e))

# ---------- 3. predictors (Stieger predictors(), day-1 runs) ----------
def robz(x): m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)); return (x - m) / s
def band(P, lo, hi): return P[..., lo:hi + 1].mean(-1)
def predictors(s, win='iti_car', runsel='day1', trials='all'):
    d = load(s)
    ks = [k for k, ri in enumerate(d['runinfo']) if ri['day'] == 1]
    if runsel == 'first':
        ks = [k for k in ks if d['runinfo'][k]['cond'] == 'LR_MI']
    P = np.concatenate([d[win][k] for k in ks]).astype(float)            # trials x 62 x 41
    ok = ~np.isnan(P).any((1, 2)); P = P[ok]
    if trials == 'odd': P = P[::2]
    if trials == 'even': P = P[1::2]
    badch = np.zeros(62, bool)
    cnt = np.zeros(62)
    for k in ks:
        for c in d['noisechan'][k]: cnt[c - 1] += 1
    badch |= cnt > len(ks) / 2                                              # flagged noisy in > half of the runs used
    lb = np.log10(P[:, :, 1:41].mean(-1))
    badch |= robz(np.median(lb, 0)) > 3
    trial_ok = np.abs(robz(lb[:, ~badch].mean(1))) < 3
    P = P[trial_ok]
    out = {'n_trials': int(trial_ok.sum()), 'n_badch': int(badch.sum())}
    for b, (lo, hi) in BANDS.items():
        ch = np.log10(band(P.mean(0), lo, hi)); ch[badch] = np.nan; out[b] = ch
    return out
def roi_table(pr):
    D = pd.DataFrame(index=sorted(pr))
    for roi, chs in ROI.items():
        idx = [LAB.index(c) for c in chs]
        for b in BANDS: D[f'{roi}_{b}'] = [np.nanmean(pr[s][b][idx]) for s in D.index]
    D['n_trials'] = [pr[s]['n_trials'] for s in D.index]; D['n_badch'] = [pr[s]['n_badch'] for s in D.index]
    return D

# ---------- stats helpers ----------
def boot_ci(x, y, fn, n=10000):
    idx = rng.integers(0, len(x), (n, len(x)))
    v = np.array([fn(x[i], y[i]) for i in idx]); return np.nanpercentile(v, [2.5, 97.5])
pear = lambda a, b: stats.pearsonr(a, b)[0]
def corr_row(x, y, label, nboot=5000):
    x, y = np.asarray(x, float), np.asarray(y, float); m = ~(np.isnan(x) | np.isnan(y)); x, y = x[m], y[m]
    r, p = stats.pearsonr(x, y); rs, ps = stats.spearmanr(x, y); ci = boot_ci(x, y, pear, nboot)
    return dict(analysis=label, n=len(x), r=r, p=p, ci_lo=ci[0], ci_hi=ci[1], rho=rs, p_rho=ps)
def ols(df, y, xs):
    X = sm.add_constant((df[xs] - df[xs].mean()) / df[xs].std()); Y = (df[y] - df[y].mean()) / df[y].std()
    return sm.OLS(Y, X, missing='drop').fit()

if __name__ == '__main__':
    pr = {s: predictors(s) for s in SUBJ}
    P = roi_table(pr)
    D = O.join(P, how='inner').astype(float)
    incl = D.slope.notna() & D.frontal_alpha.notna()
    D = D[incl]
    D.to_csv(f"{ROOT}/results/subject_table_full.csv")
    out = []
    prim = corr_row(D.frontal_alpha, D.slope, 'PRIMARY frontal alpha (day-1 1s ITI, CAR) vs within-condition FE PVC slope over days 1-5', 10000)
    out.append(prim)
    for roi in ROI:
        for b in BANDS:
            if roi == 'frontal' and b == 'alpha': continue
            out.append(corr_row(D[f'{roi}_{b}'], D.slope, f'EXPL {roi} {b} vs slope'))
    for oc in ('slope_meanz', 'slope_blup', 'slope_2D', 'slope_1D', 'slope_log', 'lastfirst', 'gain', 'slope_run', 'slope_MI', 'slope_OSA', 'slope_MIOSA'):
        out.append(corr_row(D.frontal_alpha, D[oc], f'EXPL frontal alpha vs {oc}'))
        out.append(corr_row(D.frontal_delta, D[oc], f'EXPL frontal delta(1-4) vs {oc}'))
    for c in cs_cols:
        out.append(corr_row(D.frontal_alpha, D[c], f'EXPL frontal alpha vs per-condition slope {c[3:]}'))
    alt = {}
    for win in ('pre2_car', 'tgt_car', 'iti_raw'):
        alt[win] = roi_table({s: predictors(s, win) for s in D.index.astype(int)})
        out.append(corr_row(alt[win].frontal_alpha, D.slope, f'SENS frontal alpha window/ref={win}'))
        out.append(corr_row(alt[win].frontal_delta, D.slope, f'EXPL frontal delta window/ref={win}'))
    alt['first'] = roi_table({s: predictors(s, 'iti_car', 'first') for s in D.index.astype(int)})
    out.append(corr_row(alt['first'].frontal_alpha, D.slope, 'SENS frontal alpha, earliest block only (day-1 LR_MI runs)'))
    out.append(corr_row(D.base, D.slope, 'baseline PVC (day 1) vs slope'))
    out.append(corr_row(D.frontal_alpha, D.base, 'frontal alpha vs baseline PVC'))
    out.append(corr_row(D.frontal_alpha, D.mean_perf, 'frontal alpha vs mean PVC'))
    R = pd.DataFrame(out); R.to_csv(f"{ROOT}/results/correlations.csv", index=False)
    pd.set_option('display.width', 250, 'display.max_colwidth', 95); print(R.round(3).to_string())
    reg = {'mixed_model': MM}
    for name, xs in (('alpha', ['frontal_alpha']), ('alpha+base', ['frontal_alpha', 'base']),
                     ('delta+base', ['frontal_delta', 'base']), ('alpha+delta+base', ['frontal_alpha', 'frontal_delta', 'base'])):
        dd = D.dropna(subset=xs + ['slope']); f = ols(dd, 'slope', xs)
        reg[name] = dict(n=int(f.nobs), r2=f.rsquared, beta=f.params.round(3).to_dict(), p=f.pvalues.round(4).to_dict(), ci=f.conf_int().round(3).values.tolist())
        print(name, reg[name])
    json.dump(reg, open(f"{ROOT}/results/regressions.json", 'w'), indent=1, default=float)
    # ---- channel map ----
    CM = {}
    for b in ('alpha', 'delta'):
        A = np.array([pr[int(s)][b] for s in D.index]); y = D.slope.values
        rr, pp = np.full(62, np.nan), np.full(62, np.nan)
        for c in range(62):
            m = ~np.isnan(A[:, c])
            if m.sum() > 10: rr[c], pp[c] = stats.pearsonr(A[m, c], y[m])
        v = ~np.isnan(pp); q = np.full(62, np.nan); order = np.argsort(pp[v]); pv = pp[v][order]
        qv = np.minimum.accumulate((pv * v.sum() / (np.arange(len(pv)) + 1))[::-1])[::-1]; tmp = np.empty(len(pv)); tmp[order] = np.minimum(qv, 1); q[v] = tmp
        Af = np.where(np.isnan(A), np.nanmean(A, 0), A); Z = (Af - Af.mean(0)) / Af.std(0); mx = []
        for _ in range(5000):
            yp = rng.permutation(y); mx.append(np.nanmax(np.abs((Z * ((yp - yp.mean()) / yp.std())[:, None]).mean(0))))
        pmax = [np.mean(np.array(mx) >= abs(r)) if not np.isnan(r) else np.nan for r in rr]
        CM[b] = pd.DataFrame(dict(ch=LAB, r=rr, p=pp, q_fdr=q, p_maxperm=pmax)); CM[b].to_csv(f"{ROOT}/results/chanmap_{b}.csv", index=False)
        print(b, 'min q', np.nanmin(q), 'min p_maxperm', np.nanmin(pmax), 'max |r|', np.nanmax(np.abs(rr)), 'at', LAB[int(np.nanargmax(np.abs(rr)))])
    # ---- COMMON_SPEC subject table ----
    T = pd.DataFrame(dict(dataset='Forenzo2023', subject=[f'Subject{int(s):02d}' for s in D.index], n_units=D.n_units.astype(int).values,
        unit_type='session', slope=D.slope.values, slope_z=((D.slope - D.slope.mean()) / D.slope.std()).values,
        baseline_perf=D.base.values, mean_perf=D.mean_perf.values, frontal_alpha=D.frontal_alpha.values,
        frontal_alpha713=D.frontal_alpha713.values, frontal_delta=D.frontal_delta.values, posterior_alpha=D.posterior_alpha.values,
        mu_alpha=D.mu_alpha.values, eeg_source='task', group='MI/OSA/MIOSA all subjects (within-subject conditions)',
        notes='slope = within-condition (condition FE) OLS slope of PVC (%) on day 1-5; predictor = day-1 1 s pre-cue ITI, CAR; delta 1-4 Hz; prior-BCI-experience labels unavailable'))
    T['frontal_alpha_iti'] = D.frontal_alpha.values; T['frontal_delta_iti'] = D.frontal_delta.values
    T['frontal_delta13_iti'] = D.frontal_delta13.values
    T['frontal_alpha_pre2s'] = alt['pre2_car'].frontal_alpha.values
    for k in ('slope_meanz', 'slope_blup', 'slope_2D', 'slope_1D', 'n_cells', 'n_trials'): T[k] = D[k].values
    T.to_csv(f"{ROOT}/results/subject_table.csv", index=False)
    # ---- figures ----
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, mne
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    ax[0].scatter(D.frontal_alpha, D.slope, c='k'); b_, a_ = np.polyfit(D.frontal_alpha, D.slope, 1); xx = np.linspace(D.frontal_alpha.min(), D.frontal_alpha.max(), 10); ax[0].plot(xx, a_ + b_ * xx, 'r-')
    ax[0].set(xlabel='Day-1 frontal log10 alpha (1 s pre-cue ITI)', ylabel='Within-condition PVC slope (pp/day)', title=f"PRIMARY: r={prim['r']:.2f} [{prim['ci_lo']:.2f},{prim['ci_hi']:.2f}] p={prim['p']:.3f}, n={prim['n']}")
    ax[1].scatter(D.frontal_delta, D.slope, c='k'); ax[1].set(xlabel='Day-1 frontal log10 delta (1-4 Hz)', ylabel='slope', title='Exploratory: delta')
    ax[2].scatter(D.base, D.slope, c='k'); ax[2].set(xlabel='Day-1 PVC (%)', ylabel='slope', title='Baseline performance vs slope')
    plt.tight_layout(); plt.savefig(f"{ROOT}/figures/primary_scatter.png", dpi=130); plt.close()
    try:
        mont = mne.channels.make_standard_montage('standard_1005'); pos = {k.upper(): v for k, v in mont.get_positions()['ch_pos'].items()}
        keep = [i for i, c in enumerate(LAB) if c in pos]; xy = np.array([pos[LAB[i]][:2] for i in keep])
        fig, ax = plt.subplots(1, 2, figsize=(9, 4.5))
        for a, b in zip(ax, ('alpha', 'delta')):
            im, _ = mne.viz.plot_topomap(np.nan_to_num(CM[b].r.values)[keep], xy, axes=a, show=False, vlim=(-.6, .6), cmap='RdBu_r', sensors=True)
            a.set_title(f'{b}: r(day-1 log power, slope)\nFDR-sig channels={int((CM[b].q_fdr < .05).sum())}', fontsize=10)
        fig.colorbar(im, ax=ax, shrink=.7, label='Pearson r'); plt.savefig(f"{ROOT}/figures/channel_map.png", dpi=130); plt.close()
    except Exception as e: print('topomap failed', e)
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
    g = cells.groupby(['cond', 'day']).pvc.agg(['mean', 'sem']).reset_index()
    for c in CONDS:
        gc = g[g.cond == c]; ax[0].errorbar(gc.day + (CONDS.index(c) - 5) * .03, gc['mean'], gc['sem'], marker='o', label=c)
    ax[0].legend(fontsize=7, ncol=2); ax[0].set(xlabel='day', ylabel='PVC %', title='Group PVC by condition and day')
    ax[1].hist(D.slope, 15); ax[1].set(xlabel='within-condition slope (pp/day)', title=f'Slope distribution; mean={D.slope.mean():.2f}')
    plt.tight_layout(); plt.savefig(f"{ROOT}/figures/learning_curves.png", dpi=130)
    print('slope mean/sd', D.slope.mean(), D.slope.std(), 'n', len(D), 'one-sample p', stats.ttest_1samp(D.slope, 0).pvalue)
