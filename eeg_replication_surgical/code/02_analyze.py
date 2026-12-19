"""Analysis per PREREG.md (+ Amendment 1). Run after 01_extract.py (fls, ras).
Outputs: results/*.csv|json|txt, figures/*.png"""
import glob, json, os, numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R, F = f"{ROOT}/results", f"{ROOT}/figures"
os.makedirs(R, exist_ok=True); os.makedirs(F, exist_ok=True)
rng = np.random.default_rng(2012)
ROI = {'frontal': ['AF3', 'AF4', 'F3', 'F1', 'Fz', 'F2', 'F4'],
       'posterior': ['O1', 'O2', 'PO3', 'POz', 'PO4'],
       'mu': ['C3', 'Cz', 'C4'], 'Fz': ['Fz']}
FRONT_FALLBACK = ['AFz', 'AFF1', 'AFF2', 'AFp3h', 'AFp4h', 'AFF5h', 'AFF6h', 'FFC1h', 'FFC2h', 'FFC3h', 'FFC4h', 'F5', 'F6']
BANDS = {'alpha': (8, 12), 'alpha713': (7, 13), 'delta': (1, 4)}
SCALE = {1: (5, 25), 2: (5, 25), 3: (8, 40)}
TASKN = {1: 'peg', 2: 'cut', 3: 'suture'}

# ------------------------------------------------------------------ behaviour (FLS)
def load_fls_beh():
    d = pd.read_csv(f"{ROOT}/data/PerformanceScores.csv", encoding='utf-8-sig')
    d.columns = ['eeg', 'eye', 'subj_col', 'sex', 'age', 'hand', 'eye_dom', 'task_col', 'try_col', 'perf', 'min', 'max']
    d['key'] = d.eeg.str.strip("'").str.replace('.edf', '', regex=False).replace('9_1_51', '9_1_5')
    d[['subj', 'task', 'att']] = d.key.str.split('_', expand=True).astype(int)
    d['colkey'] = d.subj_col.astype(str) + '_' + d.task_col.astype(str) + '_' + d.try_col.astype(str)
    agree = d.key == d.colkey
    demo = d.groupby('subj_col')[['sex', 'age', 'hand']].agg(lambda s: s.mode().iloc[0])  # demographic columns shift together with Subject ID
    b = d[['subj', 'task', 'att', 'perf', 'key']].copy()
    b['lo'] = b.task.map(lambda t: SCALE[t][0]); b['hi'] = b.task.map(lambda t: SCALE[t][1])
    return b.sort_values(['subj', 'task', 'att']).reset_index(drop=True), demo, int((~agree).sum())

beh, demo, n_misaligned = load_fls_beh()
exp = pd.read_csv(f"{ROOT}/data/shafiei2023_table1_experience.csv")
exp.columns = ['subj', 'ras_hours', 'lap_cases', 'yrs_clin', 'yrs_lap', 'level']
exp = exp.set_index('subj'); exp['log_ras'] = np.log10(1 + exp.ras_hours)
exp['trained'] = (exp.level != 'Pre-medical student').astype(float)

def zs(x): x = np.asarray(x, float); return (x - np.nanmean(x)) / np.nanstd(x, ddof=1)
def ols_slope(x, y): return np.polyfit(np.asarray(x, float), np.asarray(y, float), 1)[0]

def task_outcomes(b, min_att=3, durations=None):
    """per subject x task outcome measures, then z within task, then mean across tasks"""
    rows = []
    for (s, t), g in b.groupby(['subj', 'task']):
        g = g.dropna(subset=['perf']).sort_values('att')
        if len(g) < min_att: continue
        x, y = g.att.values.astype(float), g.perf.values
        hi = SCALE[t][1]
        rows.append(dict(subj=s, task=t, n=len(g), slope=ols_slope(x, y), logslope=ols_slope(np.log(x), y),
                         diff=y[-1] - y[0], hgain=(y[-1] - y[0]) / (hi - y[0]) if hi > y[0] else np.nan,
                         first=y[0], first_frac=y[0] / hi))
    T = pd.DataFrame(rows)
    for c in ('slope', 'logslope', 'diff', 'hgain'):
        T[c + '_z'] = T.groupby('task')[c].transform(zs)
    return T

# baseline (attempt-1) and mean performance z within task over ALL subjects
beh['perf_z_all'] = beh.groupby('task').perf.transform(zs)
first = beh[beh.att == beh.groupby(['subj', 'task']).att.transform('min')].copy()
first['first_z'] = first.groupby('task').perf.transform(zs)

T3 = task_outcomes(beh, 3)
T2 = task_outcomes(beh, 2)

def subject_outcomes(T):
    g = T.groupby('subj')
    O = pd.DataFrame({'slope': g.slope_z.mean(), 'logslope': g.logslope_z.mean(), 'diff': g.diff_z.mean(),
                      'hgain': g.hgain_z.mean(), 'n_units': g.n.sum(), 'n_tasks': g.size()})
    for t in (1, 2, 3):
        tt = T[T.task == t].set_index('subj')
        O[f'slope_raw_{TASKN[t]}'] = tt.slope; O[f'slope_z_{TASKN[t]}'] = tt.slope_z
    # baseline perf over tasks that entered the slope
    fz = first.set_index(['subj', 'task']).first_z
    O['baseline_perf'] = [np.mean([fz[(s, t)] for t in T[T.subj == s].task]) for s in O.index]
    O['mean_perf'] = beh.groupby('subj').perf_z_all.mean().reindex(O.index)
    O['max_first_frac'] = g.first_frac.max()
    return O

O3, O2 = subject_outcomes(T3), subject_outcomes(T2)

# completion-time (EDF duration) learning measure: slope of log duration, z within task
# ------------------------------------------------------------------ EEG features (FLS)
def file_features(path, ref_bands=BANDS):
    z = np.load(path, allow_pickle=True)
    lab = [str(l) for l in z['labels']]; good = z['good']; P = z['psd'][z['ep_ok']] if len(z['ep_ok']) else z['psd']
    out = dict(dur=float(z['dur']), hf=float(z['hf']), n_good=int(good.sum()), n_ep=int(len(P)), hdr_date=str(z['hdr_date']),
               hdr_time=str(z['hdr_time']))
    if len(P) < 5 or good.sum() < 2: return out, None
    M = P.mean(0).astype(float)  # ch x 46
    tot = M[:, 1:41].mean(1)
    chan = {}
    for b, (lo, hi) in ref_bands.items():
        bp = M[:, lo:hi + 1].mean(1)
        rel = np.log10(bp / tot); ab = np.log10(bp)
        rel[~good] = np.nan; ab[~good] = np.nan
        chan[b] = rel; chan[b + '_abs'] = ab
    # spectral exponent (2-40 Hz) on median of good channels
    fr = np.arange(46)
    out['expo'] = float(np.polyfit(np.log10(fr[2:41]), np.log10(np.median(M[good, 2:41], 0)), 1)[0])
    # split-half (odd/even epochs) relative frontal alpha
    for nm, sl in (('odd', slice(0, None, 2)), ('even', slice(1, None, 2))):
        Mh = P[sl].mean(0).astype(float); rel = np.log10(Mh[:, 8:13].mean(1) / Mh[:, 1:41].mean(1)); rel[~good] = np.nan
        chan['alpha_' + nm] = rel
    for roi, chs in ROI.items():
        idx = [lab.index(c) for c in chs if c in lab and good[lab.index(c)]]
        if roi == 'frontal' and not idx:
            idx = [lab.index(c) for c in FRONT_FALLBACK if c in lab and good[lab.index(c)]]
            out['frontal_fallback'] = bool(idx)
        out[f'n_{roi}'] = len(idx)
        for k, v in chan.items():
            out[f'{roi}_{k}'] = float(np.nanmean(v[idx])) if idx else np.nan
    return out, (lab, chan)

def eeg_table(ds):
    rows, chans = [], {}
    for p in sorted(glob.glob(f"{ROOT}/feats/{ds}/*.npz")):
        s, t, a = map(int, os.path.basename(p)[:-4].split('_'))
        o, ch = file_features(p)
        rows.append(dict(subj=s, task=t, att=a, **o))
        if ch is not None: chans[(s, t, a)] = ch
    return pd.DataFrame(rows), chans

E, CH = eeg_table('fls')
E['regime_raw'] = (E.hf > -2).astype(float)
E.to_csv(f"{R}/eeg_file_features_fls.csv", index=False)
# completion time slopes
dur = E[['subj', 'task', 'att', 'dur']].copy(); dur['logdur'] = np.log10(dur.dur)
rows = []
for (s, t), g in dur.groupby(['subj', 'task']):
    if len(g) >= 3: rows.append(dict(subj=s, task=t, tslope=ols_slope(g.att, g.logdur)))
TD = pd.DataFrame(rows); TD['tslope_z'] = TD.groupby('task').tslope.transform(zs)
O3['time_slope'] = TD.groupby('subj').tslope_z.mean().reindex(O3.index)

FEATS = ['frontal_alpha', 'frontal_alpha_abs', 'frontal_alpha713', 'frontal_delta', 'posterior_alpha', 'mu_alpha',
         'Fz_alpha', 'frontal_alpha_odd', 'frontal_alpha_even', 'posterior_alpha_abs', 'frontal_delta_abs']
def subject_predictors(E, tasks=(1, 2, 3)):
    e1 = E[(E.att == 1) & E.task.isin(tasks)]
    P = e1.groupby('subj')[FEATS].mean()
    P['n_eeg_files'] = e1.dropna(subset=['frontal_alpha']).groupby('subj').size().reindex(P.index).fillna(0)
    P['n_frontal_ch'] = e1.groupby('subj').n_frontal.mean()
    P['regime_raw'] = e1.groupby('subj').regime_raw.mean()
    P['expo'] = e1.groupby('subj').expo.mean()
    P['fallback'] = e1.groupby('subj').frontal_fallback.apply(lambda s: bool(np.nansum(s.astype(float))) if s.notna().any() else False)
    return P
P = subject_predictors(E)
P1 = subject_predictors(E, (1,))

# ------------------------------------------------------------------ stats helpers
def boot_ci(x, y, n=10000, fn=lambda a, b: np.corrcoef(a, b)[0, 1]):
    idx = rng.integers(0, len(x), (n, len(x)))
    v = np.array([fn(x[i], y[i]) for i in idx]); v = v[~np.isnan(v)]
    return np.percentile(v, [2.5, 97.5])
def corr_row(x, y, label, nboot=10000):
    x, y = np.asarray(x, float), np.asarray(y, float); m = ~(np.isnan(x) | np.isnan(y)); x, y = x[m], y[m]
    if len(x) < 5: return dict(analysis=label, n=len(x))
    r, p = stats.pearsonr(x, y); rs, ps = stats.spearmanr(x, y); ci = boot_ci(x, y, nboot)
    return dict(analysis=label, n=len(x), r=r, p=p, ci_lo=ci[0], ci_hi=ci[1], rho=rs, p_rho=ps)
def ols(df, y, xs):
    dd = df[xs + [y]].dropna().astype(float)
    X = sm.add_constant((dd[xs] - dd[xs].mean()) / dd[xs].std()); Y = (dd[y] - dd[y].mean()) / dd[y].std()
    f = sm.OLS(Y, X).fit()
    return dict(n=int(f.nobs), r2=round(f.rsquared, 3), beta={k: round(v, 3) for k, v in f.params.items()},
                p={k: round(v, 4) for k, v in f.pvalues.items()},
                ci={k: [round(a, 3), round(b, 3)] for k, (a, b) in zip(f.params.index, f.conf_int().values)})

if __name__ == '__main__':
    log = open(f"{R}/analysis_stdout.txt", 'w')
    def pr(*a):
        s = ' '.join(str(x) for x in a); print(s); log.write(s + '\n')
    pd.set_option('display.width', 250, 'display.max_colwidth', 100, 'display.max_columns', 40)
    pr(f"PerformanceScores rows whose EEG-file key disagrees with Subject/Task/Try columns: {n_misaligned} (scores keyed by EEG file name)")
    pr("EDF header dates (export dates, not recording dates):", E.hdr_date.value_counts().to_dict())
    D = O3.join(P, how='inner').join(exp).join(demo)
    D['age'] = D.age.astype(float)
    D = D[D.frontal_alpha.notna()]
    D.to_csv(f"{R}/subject_table_primary.csv")
    out = []
    prim = corr_row(D.frontal_alpha, D.slope, 'PRIMARY rel. frontal alpha (attempt-1 mean over tasks) vs mean task-wise z-slope (>=3 attempts)')
    out.append(prim)
    pr('PRIMARY', {k: (round(v, 4) if isinstance(v, float) else v) for k, v in prim.items()})
    # sensitivity: pre-registered absolute power
    out.append(corr_row(D.frontal_alpha_abs, D.slope, 'SENS absolute log10 frontal alpha (original prereg definition; scaling-confounded)'))
    for f_ in ('frontal_alpha713', 'Fz_alpha', 'frontal_delta', 'posterior_alpha', 'mu_alpha', 'frontal_delta_abs', 'posterior_alpha_abs'):
        out.append(corr_row(D[f_], D.slope, f'EXPL {f_} vs slope'))
    # task-1 (peg) attempt-1 only
    D1 = O3.join(P1, how='inner')
    out.append(corr_row(D1.frontal_alpha, D1.slope, 'EXPL peg-transfer attempt-1 only rel. frontal alpha vs slope'))
    # alternative outcomes
    for oc in ('logslope', 'diff', 'hgain', 'time_slope'):
        out.append(corr_row(D.frontal_alpha, D[oc], f'EXPL frontal alpha vs {oc}'))
        out.append(corr_row(D.frontal_delta, D[oc], f'EXPL frontal delta vs {oc}'))
    for t in TASKN.values():
        out.append(corr_row(D.frontal_alpha, D[f'slope_raw_{t}'], f'EXPL frontal alpha vs raw slope, task {t}'))
    D2 = O2.join(P, how='inner'); D2 = D2[D2.frontal_alpha.notna()]
    out.append(corr_row(D2.frontal_alpha, D2.slope, 'EXPL incl. 2-attempt subjects (>=2 attempts per task)'))
    # regime-restricted
    for rg, nm in ((1, 'raw-like'), (0, 'filtered-like')):
        dd = D[np.round(D.regime_raw) == rg]
        out.append(corr_row(dd.frontal_alpha, dd.slope, f'EXPL within export regime {nm} (subject-majority)'))
    dd = D[D.max_first_frac < .9]
    out.append(corr_row(dd.frontal_alpha, dd.slope, 'EXPL excluding subjects with any first attempt >= 90% of max'))
    for g, nm in ((0, 'novices (pre-med)'), (1, 'trained')):
        dd = D[D.trained == g]; out.append(corr_row(dd.frontal_alpha, dd.slope, f'EXPL {nm} only'))
    # baseline / experience relations
    out.append(corr_row(D.baseline_perf, D.slope, 'baseline perf (attempt-1 z) vs slope'))
    out.append(corr_row(D.log_ras, D.slope, 'log RAS hours vs slope'))
    out.append(corr_row(D.frontal_alpha, D.baseline_perf, 'frontal alpha vs baseline perf'))
    out.append(corr_row(D.frontal_alpha, D.mean_perf, 'frontal alpha vs mean perf'))
    out.append(corr_row(D.frontal_alpha, D.regime_raw, 'frontal alpha vs export regime (QC)'))
    Rt = pd.DataFrame(out); Rt.to_csv(f"{R}/correlations.csv", index=False)
    pr(Rt.round(3).to_string())
    # regressions
    reg = {}
    for name, xs in (('alpha', ['frontal_alpha']), ('alpha+base', ['frontal_alpha', 'baseline_perf']),
                     ('alpha+base+exp', ['frontal_alpha', 'baseline_perf', 'log_ras']),
                     ('alpha+base+exp+age', ['frontal_alpha', 'baseline_perf', 'log_ras', 'age']),
                     ('alpha+base+trained', ['frontal_alpha', 'baseline_perf', 'trained']),
                     ('alpha+base+exp+regime', ['frontal_alpha', 'baseline_perf', 'log_ras', 'regime_raw']),
                     ('abs_alpha+base+exp', ['frontal_alpha_abs', 'baseline_perf', 'log_ras']),
                     ('delta+base+exp', ['frontal_delta', 'baseline_perf', 'log_ras'])):
        reg[name] = ols(D, 'slope', xs); pr('REG', name, reg[name])
    json.dump(reg, open(f"{R}/regressions.json", 'w'), indent=1, default=float)
    # ---------------- channel map (relative alpha & delta; mean over attempt-1 files)
    import mne
    labs_all = sorted({l for (lab, ch) in CH.values() for l in lab})
    CM = {}
    for b in ('alpha', 'delta'):
        A = pd.DataFrame(index=D.index, columns=labs_all, dtype=float)
        for s in D.index:
            vals = [pd.Series(CH[k][1][b], index=CH[k][0]) for k in CH if k[0] == s and k[2] == 1]
            if vals: A.loc[s] = pd.concat(vals, axis=1).mean(1).reindex(labs_all)
        rr, pp, nn = [], [], []
        for c in labs_all:
            m = A[c].notna() & D.slope.notna()
            if m.sum() >= 10: r_, p_ = stats.pearsonr(A.loc[m, c], D.slope[m]); rr.append(r_); pp.append(p_); nn.append(int(m.sum()))
            else: rr.append(np.nan); pp.append(np.nan); nn.append(int(m.sum()))
        pp = np.array(pp); q = np.full(len(pp), np.nan); v = ~np.isnan(pp)
        if v.any():
            from statsmodels.stats.multitest import multipletests
            q[v] = multipletests(pp[v], method='fdr_bh')[1]
        CM[b] = pd.DataFrame(dict(ch=labs_all, r=rr, p=pp, q_fdr=q, n=nn)); CM[b].to_csv(f"{R}/chanmap_{b}.csv", index=False)
        pr(f'chanmap {b}: n channels tested={int(v.sum())}, max|r|={np.nanmax(np.abs(rr)):.2f}, min p={np.nanmin(pp):.4f}, min q={np.nanmin(q):.3f}, n FDR<.05={int(np.nansum(q < .05))}')
    # ---------------- figures
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.6))
    c = D.trained.map({0: 'tab:blue', 1: 'tab:red'})
    ax[0].scatter(D.frontal_alpha, D.slope, c=c, s=40)
    for s, row in D.iterrows(): ax[0].annotate(str(s), (row.frontal_alpha, row.slope), fontsize=7, alpha=.6)
    b_, a_ = np.polyfit(D.frontal_alpha, D.slope, 1); xx = np.linspace(D.frontal_alpha.min(), D.frontal_alpha.max(), 10); ax[0].plot(xx, a_ + b_ * xx, 'k-')
    ax[0].set(xlabel='Attempt-1 relative frontal alpha, log10(8-12 / 1-40 Hz)', ylabel='Learning slope (mean task-wise z)',
              title=f"PRIMARY r={prim['r']:.2f} [{prim['ci_lo']:.2f},{prim['ci_hi']:.2f}] p={prim['p']:.3f} n={prim['n']}\nblue=pre-med, red=trained")
    ax[1].scatter(D.frontal_alpha_abs, D.slope, c=c); ax[1].set(xlabel='Absolute log10 frontal alpha (scaling-confounded)', ylabel='slope', title='Sensitivity: pre-registered absolute power')
    ax[2].scatter(D.baseline_perf, D.slope, c=c); ax[2].set(xlabel='Baseline (attempt-1) performance, mean z', ylabel='slope', title='Baseline vs slope (ceiling / regression to mean)')
    plt.tight_layout(); plt.savefig(f"{F}/primary_scatter.png", dpi=130); plt.close()
    # learning curves
    fig, ax = plt.subplots(1, 4, figsize=(18, 4))
    for i, t in enumerate((1, 2, 3)):
        for s, g in beh[beh.task == t].groupby('subj'):
            ax[i].plot(g.att, g.perf, '-o', ms=3, alpha=.5, color='tab:red' if exp.trained.get(s, 0) else 'tab:blue')
        m = beh[beh.task == t].groupby('att').perf.mean(); ax[i].plot(m.index, m.values, 'k-', lw=3)
        ax[i].set(title=f'Task {t} ({TASKN[t]}), scale {SCALE[t]}', xlabel='attempt', ylabel='score'); ax[i].axhline(SCALE[t][1], ls='--', c='gray')
    ax[3].hist(D.slope, 12); ax[3].set(title='Composite slope (mean task-wise z)', xlabel='slope')
    plt.tight_layout(); plt.savefig(f"{F}/learning_curves.png", dpi=130); plt.close()
    # topomaps
    try:
        mont = mne.channels.make_standard_montage('standard_1005'); pos = {k.lower(): v for k, v in mont.get_positions()['ch_pos'].items()}
        fig, ax = plt.subplots(1, 2, figsize=(10, 4.6))
        for a, b in zip(ax, ('alpha', 'delta')):
            cm = CM[b].dropna(subset=['r']); xy = np.array([pos[c.lower()][:2] for c in cm.ch])
            im, _ = mne.viz.plot_topomap(cm.r.values, xy, axes=a, show=False, vlim=(-.6, .6), cmap='RdBu_r', sensors=True)
            a.set_title(f'relative {b} vs slope (r); FDR-sig={int((cm.q_fdr < .05).sum())}')
        fig.colorbar(im, ax=ax, shrink=.7, label='Pearson r'); plt.savefig(f"{F}/channel_map.png", dpi=130); plt.close()
    except Exception as e: pr('topomap failed', e)
    # QC figure: mean relative spectrum per regime
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    for (s, t, a), (lab, ch) in CH.items():
        if a != 1: continue
        row = E[(E.subj == s) & (E.task == t) & (E.att == a)].iloc[0]
        z = np.load(f"{ROOT}/feats/fls/{s}_{t}_{a}.npz"); Pm = z['psd'][z['ep_ok']].mean(0)[z['good']]
        spec = np.log10(np.median(Pm / Pm[:, 1:41].mean(1, keepdims=True), 0))
        ax[int(row.regime_raw)].plot(np.arange(46), spec, alpha=.4)
    for i, nm in enumerate(('filtered-like export', 'raw-like export')): ax[i].set(title=f'Attempt-1 files, {nm}', xlabel='Hz', ylabel='log10 relative power'); ax[i].axvspan(8, 12, color='y', alpha=.2)
    plt.tight_layout(); plt.savefig(f"{F}/qc_spectra.png", dpi=130); plt.close()
    pr('n primary', len(D), 'subjects excluded:', sorted(set(range(1, 26)) - set(D.index)))
    log.close()
