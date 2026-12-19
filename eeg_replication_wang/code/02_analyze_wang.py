"""Analysis per PREREG.md (Wang & He 2026 KiltHub dataset). Run after 01_extract_wang.py and 00_behaviour.py.
Predictor code is the Stieger pipeline (eeg_replication_stieger/code/02_analyze.py: predictors()) applied to this dataset's
feats: per-trial Welch PSD (1 s Hann, 50% overlap) -> drop NaN trials -> robust-z bad channels (>3) and bad trials (|z|>3)
on log broadband (1-40 Hz) power -> trial-mean power per channel -> log10 -> ROI mean over good channels.
Outputs: results/*.csv|json, figures/*.png"""
import glob, json, os, re, sys, importlib, numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm, statsmodels.formula.api as smf
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(f"{ROOT}/results", exist_ok=True); os.makedirs(f"{ROOT}/figures", exist_ok=True)
rng = np.random.default_rng(2012)
GROUPS = ['BCI2000Control', 'EEGNetControl', 'TactileControl', 'JointLearning']
ROI = {'frontal': ['AF3', 'AF4', 'F3', 'F1', 'FZ', 'F2', 'F4'],          # COMMON_SPEC = Stieger frontal ROI
       'posterior': ['O1', 'OZ', 'O2', 'PO3', 'POZ', 'PO4'],           # COMMON_SPEC
       'mu': ['C3', 'CZ', 'C4'],                                       # COMMON_SPEC
       'FZ': ['FZ']}
BANDS = {'alpha': (8, 12), 'alpha713': (7, 13), 'delta': (1, 4), 'delta13': (1, 3), 'theta': (4, 7), 'beta': (13, 30), 'broad': (1, 40)}  # inclusive 1-Hz bins; delta13 = Stieger def.

# ---------------- behaviour ----------------
beh_mod = importlib.import_module('00_behaviour')
RT = beh_mod.run_table()
RT.to_csv(f"{ROOT}/results/run_table.csv", index=False)
FB = RT[RT.feedback & (RT.sess >= 1)].copy()   # tclass (LR/UD/2D) from target codes, see 00_behaviour.py

def run_pvc(d):
    return np.where(d.hits + d.misses >= 5, 100 * d.hits / (d.hits + d.misses).replace(0, np.nan), np.nan)

def slope(y, x, nmin=3):
    y, x = np.asarray(y, float), np.asarray(x, float); m = ~np.isnan(y)
    return np.polyfit(x[m], y[m], 1)[0] if m.sum() >= nmin else np.nan

def primary_runs():
    """PREREG primary series: 1D LR feedback runs 02-06 of sessions 1 and 2; x = (sess-1)*5 + run-1 (1..10)."""
    d = FB[(FB.tclass == 'LR') & FB.sess.isin([1, 2]) & (FB.run >= 2) & (FB.run <= 6)].copy()
    d['pvc_run'] = run_pvc(d); d['x'] = (d.sess - 1) * 5 + d.run - 1
    return d.sort_values(['subj', 'x'])

def outcome_table():
    d = primary_runs(); res = {}
    for s, g in d.groupby('subj'):
        y, x, oa = g.pvc_run.values.astype(float), g.x.values.astype(float), g.online_acc.values.astype(float)
        if np.sum(~np.isnan(y)) < 6: continue
        yy = y[~np.isnan(y)]
        s1, s2 = g[g.sess == 1], g[g.sess == 2]
        pv = lambda q: 100 * q.hits.sum() / (q.hits.sum() + q.misses.sum()) if (q.hits.sum() + q.misses.sum()) > 0 else np.nan
        res[s] = dict(slope=slope(y, x), slope_oacc=slope(oa, x), logslope=slope(y, np.log(x)),
                      diff=yy[-1] - yy[0], gain=yy[-2:].mean() - yy[:2].mean(), sessdiff=pv(s2) - pv(s1),
                      base=pv(s1), mean_perf=np.nanmean(y), n_runs=int(np.sum(~np.isnan(y))))
    return pd.DataFrame(res).T.astype(float), d

def session_slope(tcl, sessions=None, min_sess=3):
    """session-level trial-weighted PVC slope on task class tcl (exploratory)"""
    d = FB[FB.tclass.isin(tcl)]
    if sessions is not None: d = d[d.sess.isin(sessions)]
    sp = d.groupby(['subj', 'sess']).apply(lambda q: 100 * q.hits.sum() / (q.hits.sum() + q.misses.sum()) if q.hits.sum() + q.misses.sum() >= 10 else np.nan).rename('pvc').reset_index()
    out = {}
    for s, g in sp.dropna().groupby('subj'):
        if len(g) >= min_sess: out[s] = slope(g.pvc.values, g.sess.values)
    return pd.Series(out, dtype=float), sp

# ---------------- predictors (Stieger code, unchanged logic) ----------------
LAB = None
def robz(x): m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)); return (x - m) / s
def band(P, lo, hi): return P[..., lo:hi + 1].mean(-1)
def predictors(files, key='all_car'):
    global LAB
    Ps = []
    for f in files:
        z = np.load(f, allow_pickle=True); LAB = [str(l).upper() for l in z['labels']]
        P = z[key].astype(float); Ps.append(P[~np.isnan(P).any((1, 2))])
    P = np.concatenate(Ps)
    badch = np.array([l in ('CB1', 'CB2') for l in LAB])       # never used (outside ROIs; excluded from CAR)
    lb = np.log10(P[:, :, 1:41].mean(-1))
    badch |= robz(np.median(lb, 0)) > 3
    trial_ok = np.abs(robz(lb[:, ~badch].mean(1))) < 3
    P = P[trial_ok]
    out = {'n_trials': int(trial_ok.sum()), 'n_badch': int(badch.sum())}
    for b, (lo, hi) in BANDS.items():
        ch = np.log10(band(P.mean(0), lo, hi)); ch[badch] = np.nan; out[b] = ch
    out['P_oddeven'] = (P[::2].mean(0), P[1::2].mean(0))
    return out

def feat_files(subj, which):
    g, s = subj.split('_')
    if which == 'run0': return [f"{ROOT}/feats/{g}__{s}__{s}_run0.npz"]
    if which == 'sess01_run01': return [f"{ROOT}/feats/{g}__{s}__{s}_sess01_run01.npz"]
    if which == 'sess01_all': return sorted(glob.glob(f"{ROOT}/feats/{g}__{s}__{s}_sess01_run*.npz"))
    raise ValueError(which)

def roi_val(pr, roi, b):
    return np.nanmean(pr[b][[LAB.index(c) for c in ROI[roi]]])

# ---------------- stats helpers (Stieger) ----------------
def boot_ci(x, y, fn, n=10000):
    idx = rng.integers(0, len(x), (n, len(x)))
    v = np.array([fn(x[i], y[i]) for i in idx]); return np.nanpercentile(v, [2.5, 97.5])
pear = lambda a, b: stats.pearsonr(a, b)[0] if np.std(a) > 0 and np.std(b) > 0 else np.nan
def corr_row(x, y, label, nboot=10000):
    x, y = np.asarray(x, float), np.asarray(y, float); m = ~(np.isnan(x) | np.isnan(y)); x, y = x[m], y[m]
    r, p = stats.pearsonr(x, y); rs, ps = stats.spearmanr(x, y); ci = boot_ci(x, y, pear, nboot)
    return dict(analysis=label, n=len(x), r=r, p=p, ci_lo=ci[0], ci_hi=ci[1], rho=rs, p_rho=ps)
def zs(v): return (v - v.mean()) / v.std()

if __name__ == '__main__':
    PRIMARY_SRC = 'sess01_run01'
    O, PRUNS = outcome_table()
    PRUNS.to_csv(f"{ROOT}/results/primary_runs.csv", index=False)
    S2D, SP2D = session_slope(['2D']); SP2D.to_csv(f"{ROOT}/results/session_pvc_2D.csv", index=False)
    _, SPLR = session_slope(['LR'], min_sess=1); SPLR.to_csv(f"{ROOT}/results/session_pvc_LR.csv", index=False)
    subs_all = sorted(RT.subj.unique())
    grp = RT.groupby('subj').group.first()
    # predictors for all sources
    PR = {src: {} for src in ('sess01_run01', 'run0', 'sess01_all')}
    for s in subs_all:
        for src in PR:
            fl = [f for f in feat_files(s, src) if os.path.exists(f)]
            if fl: PR[src][s] = predictors(fl)
    PRf2 = {s: predictors(feat_files(s, PRIMARY_SRC), 'first2_car') for s in subs_all}
    PRraw = {s: predictors(feat_files(s, PRIMARY_SRC), 'all_raw') for s in subs_all}
    r0match = pd.read_csv(f"{ROOT}/results/run0_identity_match.csv").set_index('folder')

    D = pd.DataFrame(index=subs_all); D['group'] = grp
    for c in O.columns: D[c] = O[c]
    for roi in ROI:
        for b in BANDS: D[f'{roi}_{b}'] = [roi_val(PR[PRIMARY_SRC][s], roi, b) for s in D.index]
    D['n_trials_pred'] = [PR[PRIMARY_SRC][s]['n_trials'] for s in D.index]
    D['n_badch'] = [PR[PRIMARY_SRC][s]['n_badch'] for s in D.index]
    D['frontal_alpha_first2'] = [roi_val(PRf2[s], 'frontal', 'alpha') for s in D.index]
    D['frontal_alpha_rawref'] = [roi_val(PRraw[s], 'frontal', 'alpha') for s in D.index]
    D['frontal_alpha_sess1all'] = [roi_val(PR['sess01_all'][s], 'frontal', 'alpha') for s in D.index]
    D['frontal_delta_sess1all'] = [roi_val(PR['sess01_all'][s], 'frontal', 'delta') for s in D.index]
    D['run0_selfmatch'] = [r0match.loc[s.replace('_', '/'), 'rank_own'] == 1 for s in D.index]
    D['frontal_alpha_run0'] = [roi_val(PR['run0'][s], 'frontal', 'alpha') if D.loc[s, 'run0_selfmatch'] else np.nan for s in D.index]
    D['frontal_delta_run0'] = [roi_val(PR['run0'][s], 'frontal', 'delta') if D.loc[s, 'run0_selfmatch'] else np.nan for s in D.index]
    # relative alpha (exploratory only, PI addendum)
    D['frontal_alpha_rel'] = [np.nanmean([np.log10(PR[PRIMARY_SRC][s]['P_oddeven'][0][LAB.index(c), 8:13].mean() / PR[PRIMARY_SRC][s]['P_oddeven'][0][LAB.index(c), 1:41].mean()) for c in ROI['frontal']]) for s in D.index]
    # run0 performance (alt baseline)
    r0 = RT[RT.sess == 0].set_index('subj'); D['run0_pvc'] = r0.pvc
    D.to_csv(f"{ROOT}/results/subject_table_full.csv")
    A = D.dropna(subset=['slope', 'frontal_alpha']).copy()
    A['g'] = pd.Categorical(A.group, categories=GROUPS)

    out = []
    prim = corr_row(A.frontal_alpha, A.slope, 'PRIMARY frontal alpha (sess01_run01, CAR, abs log10) vs 1D PVC run-slope, sessions 1-2 runs 2-6')
    out.append(prim); print('PRIMARY', prim)
    # group-adjusted & within-group
    A['slope_wg'] = A.slope - A.groupby('group').slope.transform('mean')
    A['fa_wg'] = A.frontal_alpha - A.groupby('group').frontal_alpha.transform('mean')
    out.append(corr_row(A.fa_wg, A.slope_wg, 'frontal alpha vs slope, both centred within group (partial r | group)'))
    for gname in GROUPS:
        d = A[A.group == gname]
        if len(d) >= 5: out.append(corr_row(d.frontal_alpha, d.slope, f'frontal alpha vs slope, {gname} only'))
    d = A[A.group != 'BCI2000Control']; out.append(corr_row(d.frontal_alpha, d.slope, 'frontal alpha vs slope, 3 EEGNet-decoder groups'))
    # exploratory: bands / ROIs
    for roi in ROI:
        for b in BANDS:
            if roi == 'frontal' and b == 'alpha': continue
            out.append(corr_row(A[f'{roi}_{b}'], A.slope, f'EXPL {roi} {b} vs slope'))
    # alternative sources / windows / refs
    for c, lab in (('frontal_alpha_first2', 'first 2 s of each trial (Stieger 2-s window length)'), ('frontal_alpha_rawref', 'recorded reference'),
                   ('frontal_alpha_sess1all', 'all session-1 runs'), ('frontal_delta_sess1all', 'DELTA all session-1 runs'),
                   ('frontal_alpha_run0', 'run0 screening run (self-matched folders only)'), ('frontal_delta_run0', 'DELTA run0 (self-matched)'),
                   ('frontal_alpha_rel', 'RELATIVE alpha (alpha/1-40 Hz), exploratory per PI addendum')):
        out.append(corr_row(A[c], A.slope, f'EXPL {lab} vs slope'))
    # POST-HOC sensitivity (not pre-registered): drop one member of each mutual-best cross-folder spectral pair with
    # similarity above the 99th percentile of cross-folder similarities (possible same person in two folders)
    BPp = pd.read_csv(f"{ROOT}/results/identity_best_partner.csv").set_index('folder')
    thr = 0.55; drop = set()
    for f_, r_ in BPp.iterrows():
        o_ = r_.best_other
        if r_.r_best_other > thr and BPp.loc[o_, 'best_other'] == f_ and o_ not in drop: drop.add(f_)
    keepi = [s_ for s_ in A.index if s_.replace('_', '/') not in drop]
    print('identity-sensitivity drops:', sorted(drop))
    out.append(corr_row(A.loc[keepi, 'frontal_alpha'], A.loc[keepi, 'slope'], f'POSTHOC primary without possible duplicate persons (dropped {len(drop)})'))
    # alternative outcomes
    for oc in ('slope_oacc', 'logslope', 'diff', 'gain', 'sessdiff', 'mean_perf'):
        out.append(corr_row(A.frontal_alpha, A[oc], f'EXPL frontal alpha vs {oc}'))
    out.append(corr_row(A.frontal_delta, A.slope_oacc, 'EXPL frontal delta vs slope_oacc'))
    out.append(corr_row(A.base, A.slope, 'baseline (session-1 PVC) vs slope'))
    A['slope_2D'] = S2D.reindex(A.index)
    out.append(corr_row(A.frontal_alpha, A.slope_2D, 'EXPL frontal alpha vs 2D-phase session-level PVC slope'))
    out.append(corr_row(A.frontal_delta, A.slope_2D, 'EXPL frontal delta vs 2D-phase session-level PVC slope'))
    lr = FB[(FB.tclass == 'LR') & ~((FB.sess == 1) & (FB.run == 1))].sort_values(['subj', 'sess', 'run']).copy(); lr['pvc_run'] = run_pvc(lr)
    rs = lr.groupby('subj').apply(lambda q: slope(q.pvc_run.values, np.arange(1, len(q) + 1)))
    A['slope_allLR'] = rs.reindex(A.index)
    out.append(corr_row(A.frontal_alpha, A.slope_allLR, 'EXPL frontal alpha vs slope over ALL LR feedback runs (incl. BCI2000Control sess 3/7)'))
    R = pd.DataFrame(out); R.to_csv(f"{ROOT}/results/correlations.csv", index=False)
    pd.set_option('display.width', 250, 'display.max_colwidth', 100); print(R.round(3).to_string())

    # regressions (standardized continuous vars; group as categorical)
    reg = {}
    A['zslope'], A['zfa'], A['zfd'], A['zbase'] = zs(A.slope), zs(A.frontal_alpha), zs(A.frontal_delta), zs(A.base)
    A['zfb'] = zs(A.frontal_broad); A['zntr'] = zs(A.n_trials_pred.astype(float)); A['znbad'] = zs(A.n_badch.astype(float)) if A.n_badch.std() > 0 else 0.0
    for name, f in (('alpha', 'zslope ~ zfa'), ('alpha+base', 'zslope ~ zfa + zbase'), ('alpha+base+group', 'zslope ~ zfa + zbase + C(g)'),
                    ('alpha+group', 'zslope ~ zfa + C(g)'), ('delta+base+group', 'zslope ~ zfd + zbase + C(g)'),
                    ('alpha+delta+base+group', 'zslope ~ zfa + zfd + zbase + C(g)'),
                    ('alpha+broadband+base+group (EXPL)', 'zslope ~ zfa + zfb + zbase + C(g)'),
                    ('alpha+n_trials+n_badch+base+group (EXPL)', 'zslope ~ zfa + zntr + znbad + zbase + C(g)')):
        m = smf.ols(f, A).fit()
        reg[name] = dict(n=int(m.nobs), r2=m.rsquared, beta=m.params.round(3).to_dict(), p=m.pvalues.round(4).to_dict(),
                         ci=m.conf_int().round(3).T.to_dict('list'))
        pn = [k for k in m.params.index if k.startswith('z') and k != 'zbase'][0]
        print(name, '%s beta=%.3f p=%.4f' % (pn, m.params[pn], m.pvalues[pn]), 'R2=%.3f' % m.rsquared, {k: round(v, 3) for k, v in m.params.items()})
    # BCI2000 group alone with baseline
    d = A[A.group == 'BCI2000Control'].copy()
    if len(d) >= 5:
        for c in ('zslope', 'zfa', 'zbase'): d[c] = zs(d[c.replace('zslope', 'slope').replace('zfa', 'frontal_alpha').replace('zbase', 'base')])
        m = smf.ols('zslope ~ zfa + zbase', d).fit()
        reg['BCI2000Control: alpha+base'] = dict(n=int(m.nobs), r2=m.rsquared, beta=m.params.round(3).to_dict(), p=m.pvalues.round(4).to_dict())
    json.dump(reg, open(f"{ROOT}/results/regressions.json", 'w'), indent=1, default=float)
    A.to_csv(f"{ROOT}/results/subject_table_primary.csv")

    # channel map (alpha & delta), BH-FDR + max-r permutation  (Stieger code)
    CM = {}
    for b in ('alpha', 'delta'):
        Am = np.array([PR[PRIMARY_SRC][s][b] for s in A.index]); y = A.slope.values.astype(float)
        nch = Am.shape[1]; rr, pp = np.full(nch, np.nan), np.full(nch, np.nan)
        for c in range(nch):
            m = ~np.isnan(Am[:, c])
            if m.sum() > 10: rr[c], pp[c] = stats.pearsonr(Am[m, c], y[m])
        v = ~np.isnan(pp); q = np.full(nch, np.nan); order = np.argsort(pp[v]); pv = pp[v][order]
        qv = np.minimum.accumulate((pv * v.sum() / (np.arange(len(pv)) + 1))[::-1])[::-1]; tmp = np.empty(len(pv)); tmp[order] = np.minimum(qv, 1); q[v] = tmp
        Af = np.where(np.isnan(Am), np.nanmean(Am, 0), Am); Af = Af[:, v]; Z = (Af - Af.mean(0)) / Af.std(0); mx = []
        for _ in range(5000):
            yp = rng.permutation(y); mx.append(np.max(np.abs((Z * ((yp - yp.mean()) / yp.std())[:, None]).mean(0))))
        pmax = [np.mean(np.array(mx) >= abs(r)) if not np.isnan(r) else np.nan for r in rr]
        CM[b] = pd.DataFrame(dict(ch=LAB, r=rr, p=pp, q_fdr=q, p_maxperm=pmax)); CM[b].to_csv(f"{ROOT}/results/chanmap_{b}.csv", index=False)
        print(b, 'min q', np.nanmin(q), 'min p_maxperm', np.nanmin(pmax), 'max |r|', np.nanmax(np.abs(rr)), 'at', LAB[int(np.nanargmax(np.abs(rr)))])

    # ---------------- COMMON_SPEC subject table ----------------
    T = pd.DataFrame(index=D.index)
    T['dataset'] = 'Wang2026_KiltHub32293995'; T['subject'] = D.index
    T['n_units'] = D.n_runs; T['unit_type'] = 'run'; T['slope'] = D.slope
    T['slope_z'] = (D.slope - D.slope.mean()) / D.slope.std()
    T['baseline_perf'] = D.base; T['mean_perf'] = D.mean_perf
    T['frontal_alpha'] = D.frontal_alpha; T['frontal_alpha713'] = D.frontal_alpha713; T['frontal_delta'] = D.frontal_delta
    T['posterior_alpha'] = D.posterior_alpha; T['mu_alpha'] = D.mu_alpha
    T['eeg_source'] = 'task'; T['group'] = D.group
    T['notes'] = [f"pred=sess01_run01 ({'BCI2000 LR feedback' if g == 'BCI2000Control' else 'EEGNet no-feedback MI calibration'}) whole-trial feedback/MI window, no ITI released; "
                  f"slope=PVC (hits/(hits+misses)) per run, 1D LR feedback runs 2-6 of sessions 1-2 (pp/run)" + ('' if D.loc[s, 'run0_selfmatch'] else '; run0 EEG does not match this folder') for s, g in zip(D.index, D.group)]
    # extra pooling columns: ITI proxy = Stieger-identical 2-s window (first 2 s of each trial; earliest available segment, NOT a true ITI)
    T['frontal_alpha_iti'] = D.frontal_alpha_first2
    T['frontal_delta_iti'] = [roi_val(PRf2[s], 'frontal', 'delta13') for s in D.index]
    T['iti_note'] = 'NO ITI IN RELEASED DATA: proxy = first 2000 ms after trial (feedback/MI) onset of sess01_run01, Stieger estimator; delta 1-3 Hz (Stieger def.)'
    T['slope_groupcentered'] = A.slope_wg.reindex(T.index)
    T['slope_onlineacc'] = D.slope_oacc; T['slope_2D_session'] = S2D.reindex(T.index)
    T['frontal_alpha_run0'] = D.frontal_alpha_run0; T['run0_pvc'] = D.run0_pvc; T['n_trials_pred'] = D.n_trials_pred
    T.to_csv(f"{ROOT}/results/subject_table.csv", index=False)

    # ---------------- figures ----------------
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, mne
    cols = dict(zip(GROUPS, ['tab:gray', 'tab:blue', 'tab:orange', 'tab:green']))
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
    for gname in GROUPS:
        d = A[A.group == gname]; ax[0].scatter(d.frontal_alpha, d.slope, c=cols[gname], label=f'{gname} (n={len(d)})')
        ax[1].scatter(d.fa_wg, d.slope_wg, c=cols[gname]); ax[2].scatter(d.base, d.slope, c=cols[gname])
    b_, a_ = np.polyfit(A.frontal_alpha, A.slope, 1); xx = np.linspace(A.frontal_alpha.min(), A.frontal_alpha.max(), 10); ax[0].plot(xx, a_ + b_ * xx, 'k-')
    ax[0].legend(fontsize=7); ax[0].set(xlabel='Session-1 frontal log10 alpha (8-12 Hz, CAR)', ylabel='1D PVC slope (pp/run)',
        title=f"PRIMARY r={prim['r']:.2f} [{prim['ci_lo']:.2f},{prim['ci_hi']:.2f}] p={prim['p']:.3f} n={prim['n']}")
    ax[1].set(xlabel='frontal alpha (group-centred)', ylabel='slope (group-centred)', title='Within-group')
    ax[2].set(xlabel='baseline PVC (session-1 runs 2-6)', ylabel='slope', title='Baseline vs slope')
    plt.tight_layout(); plt.savefig(f"{ROOT}/figures/primary_scatter.png", dpi=130); plt.close()
    try:
        mont = mne.channels.make_standard_montage('standard_1005'); up = {k.upper(): v for k, v in mont.get_positions()['ch_pos'].items()}
        keep = [i for i, c in enumerate(LAB) if c in up]; xy = np.array([up[LAB[i]][:2] for i in keep])
        fig, ax = plt.subplots(1, 2, figsize=(9, 4.5))
        for a, b in zip(ax, ('alpha', 'delta')):
            im, _ = mne.viz.plot_topomap(np.nan_to_num(CM[b].r.values)[keep], xy, axes=a, show=False, vlim=(-.6, .6), cmap='RdBu_r', sensors=True)
            a.set_title(f'{b}: r(log power, slope)\nFDR q<.05 channels = {(CM[b].q_fdr < .05).sum()}', fontsize=10)
        fig.colorbar(im, ax=ax, shrink=.7, label='Pearson r'); plt.savefig(f"{ROOT}/figures/channel_map.png", dpi=130); plt.close()
    except Exception as e: print('topomap failed', e)
    sp = PRUNS.merge(grp.rename('group'), left_on='subj', right_index=True, suffixes=('_x', ''))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for gname in GROUPS:
        g = sp[sp.group == gname].groupby('x').pvc_run; ax[0].errorbar(g.mean().index, g.mean(), g.sem(), label=gname, color=cols[gname], marker='o')
    ax[0].axvline(5.5, color='k', ls=':'); ax[0].legend(fontsize=7); ax[0].set(xlabel='1D feedback run (1-5 = session 1, 6-10 = session 2)', ylabel='PVC %', title='Primary learning series by group')
    ax[1].hist([A[A.group == gg].slope for gg in GROUPS], 12, stacked=True, color=[cols[gg] for gg in GROUPS]); ax[1].set(xlabel='slope (pp/run)', title=f'Slopes; mean={A.slope.mean():.2f}')
    plt.tight_layout(); plt.savefig(f"{ROOT}/figures/learning_curves.png", dpi=130)
    print('n', len(A), 'slope mean/sd', A.slope.mean(), A.slope.std())
