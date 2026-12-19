"""COG-BCI round 2 analysis per PREREG2.md (PROTOCOL2012_SPEC).
Outcome: r from composite = a + r*ln(session), sessions 1-3 (round-1 session_scores.csv, column 'primary').
Initial performance = session-1 composite. Predictor: absolute log10 7-12 Hz power, session-1 EEG.
Outputs: results/subject_table_round2.csv, results/r2_correlations.csv, results/r2_fooof_params.npz,
results/r2_chanmap.csv, results/r2_stdout.txt (via tee), figures/*.png"""
import os, glob, warnings, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
warnings.filterwarnings('ignore')
R2 = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R1 = os.path.dirname(R2)
FE = f"{R2}/feats"
rng = np.random.default_rng(2012)
REFPAIR = ['TP7', 'TP8']
FRONTAL = ['AF3', 'AF4', 'F3', 'F1', 'Fz', 'F2', 'F4']
SUBS = range(1, 30)

# ---------------- behaviour ----------------
S = pd.read_csv(f"{R1}/results/session_scores.csv")
beh = {}
for s, g in S.groupby('subject'):
    g = g.sort_values('session').dropna(subset=['primary'])
    if len(g) < 3: continue
    b = np.polyfit(np.log(g.session.values.astype(float)), g.primary.values, 1)[0]
    beh[s] = dict(lr_log=b, init_perf=g.primary.values[0], lin_slope=np.polyfit(g.session.values, g.primary.values, 1)[0])
B = pd.DataFrame(beh).T

# ---------------- EEG ----------------
LAB_ALL = None
for f in sorted(glob.glob(f"{FE}/sub-*_ses-S1_RS_Beg_EC.npz")):
    lab = [str(l) for l in np.load(f)['labels']]
    LAB_ALL = lab if LAB_ALL is None else [l for l in LAB_ALL if l in lab]
SCALP = [l for l in LAB_ALL if l not in REFPAIR]           # common set minus ref pair (Cz excluded since absent in 1-9)
CHMAP = LAB_ALL + (['Cz'] if 'Cz' not in LAB_ALL else [])  # for topomap (Cz NaN for subs 1-9)


def robz(x):
    m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)) + 1e-12
    return (x - m) / s


def spectrum(sub, rec, ref):
    """mean log10 PSD (ch x 41 bins) on CHMAP; bad channels NaN; whole recording NaN if a ref channel is bad."""
    f = f"{FE}/sub-{sub:02d}_ses-S1_{rec}.npz"
    if not os.path.exists(f): return None
    z = np.load(f); lab = [str(l) for l in z['labels']]; bad = z['bad'].astype(bool)
    if ref == 'mast' and any(bad[lab.index(c)] for c in REFPAIR): return 'refbad'
    if ref == 'tp10' and bad[lab.index('TP10')]: return 'refbad'
    P = z[f'psd_{ref}'].astype(float)
    good = ~bad
    if ref == 'mast': good &= ~np.isin(lab, REFPAIR)
    if ref == 'tp10': good &= ~np.isin(lab, ['TP10'])
    lb = np.log10(P[:, good, 1:41].mean(-1)).mean(1)
    keep = np.abs(robz(lb)) <= 3
    M = P[keep].mean(0); M[bad] = np.nan
    if ref == 'tp10': M[lab.index('TP10')] = np.nan   # zero by construction
    out = np.full((len(CHMAP), M.shape[1]), np.nan)
    for i, c in enumerate(CHMAP):
        if c in lab: out[i] = M[lab.index(c)]
    return dict(psd=out, n_ep=int(keep.sum()), n_bad=int(bad.sum()))


def band(psd, lo=7, hi=12):
    return np.log10(psd[:, lo:hi + 1].mean(-1))


def source_spec(sub, src, ref):
    recs = ['RS_Beg_EC'] if src == 'rest' else ['MATBmed', 'MATBdiff']
    E = [spectrum(sub, r, ref) for r in recs]
    if any(e is None or isinstance(e, str) for e in E): return None
    return dict(psd=np.nanmean([e['psd'] for e in E], 0), n_ep=sum(e['n_ep'] for e in E), n_bad=np.mean([e['n_bad'] for e in E]))


idx = lambda chs: [CHMAP.index(c) for c in chs]
SPEC = {}
for src in ['rest', 'task']:
    for ref in ['mast', 'car', 'tp10', 'raw']:
        for s in SUBS:
            SPEC[(src, ref, s)] = source_spec(s, src, ref)


def predictors(src, ref):
    rows = {}
    for s in SUBS:
        e = SPEC[(src, ref, s)]
        if e is None or e['n_ep'] < 15: continue
        a = band(e['psd'])
        rows[s] = dict(all=np.nanmean(a[idx(SCALP)]), F3=a[CHMAP.index('F3')], frontal=np.nanmean(a[idx(FRONTAL)]),
                       ch=a, n_ep=e['n_ep'], n_bad=e['n_bad'])
    return rows


# ---------------- stats ----------------
def resid(y, z):
    X = np.c_[np.ones(len(z)), z]; return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


def pcorr(x, y, z):
    return np.corrcoef(resid(x, z), resid(y, z))[0, 1]


def test(x, y, z, label, nboot=10000):
    x, y, z = map(lambda v: np.asarray(v, float), (x, y, z)); m = ~(np.isnan(x) | np.isnan(y) | np.isnan(z))
    x, y, z = x[m], y[m], z[m]; n = len(x)
    r, p = stats.pearsonr(x, y)
    pr = pcorr(x, y, z); t = pr * np.sqrt((n - 3) / (1 - pr ** 2)); pp = 2 * stats.t.sf(abs(t), n - 3)
    I = rng.integers(0, n, (nboot, n))
    bs = np.array([np.corrcoef(x[i], y[i])[0, 1] for i in I])
    bp = np.array([pcorr(x[i], y[i], z[i]) for i in I])
    rho, prho = stats.spearmanr(x, y)
    return dict(analysis=label, n=n, partial_r=pr, partial_p=pp, partial_lo=np.nanpercentile(bp, 2.5),
                partial_hi=np.nanpercentile(bp, 97.5), r=r, p=p, r_lo=np.nanpercentile(bs, 2.5), r_hi=np.nanpercentile(bs, 97.5),
                rho=rho, p_rho=prho)


if __name__ == '__main__':
    pd.set_option('display.width', 250, 'display.max_colwidth', 90)
    rows = []
    PR = {(src, ref): predictors(src, ref) for src in ['rest', 'task'] for ref in ['mast', 'car', 'tp10', 'raw']}
    refbad = [s for s in SUBS if SPEC[('rest', 'mast', s)] is None and os.path.exists(f"{FE}/sub-{s:02d}_ses-S1_RS_Beg_EC.npz")]
    print('subjects with behaviour:', len(B), '| rest-mast predictors:', len(PR[('rest', 'mast')]),
          '| ref-pair bad (rest):', refbad)
    print('scalp channels in all-channel mean:', len(SCALP))
    for src in ['rest', 'task']:
        for ref in ['mast', 'car', 'tp10', 'raw']:
            P = PR[(src, ref)]; ss = [s for s in B.index if s in P]
            for site in ['all', 'F3', 'frontal']:
                nb = 10000 if (ref in ('mast', 'car')) else 2000
                tag = ('PRIMARY ' if (src, ref, site) == ('rest', 'mast', 'all') else '') + f'{src} {ref} {site} 7-12Hz'
                rows.append(test([P[s][site] for s in ss], B.loc[ss, 'lr_log'], B.loc[ss, 'init_perf'], tag, nb))
            if (src, ref) == ('rest', 'mast'):
                ss2 = [s for s in ss if s != 29]
                rows.append(test([P[s]['all'] for s in ss2], B.loc[ss2, 'lr_log'], B.loc[ss2, 'init_perf'], 'SENS rest mast all, excl sub-29', 5000))
                rows.append(test([P[s]['all'] for s in ss], B.loc[ss, 'lin_slope'], B.loc[ss, 'init_perf'], 'SENS rest mast all vs linear slope (round-1 outcome)', 5000))
    C = pd.DataFrame(rows)
    print(C.round(3).to_string(index=False))

    # ---------------- FOOOF (exploratory) ----------------
    from fooof import FOOOF
    freqs = np.arange(41.0)
    FO = {}
    for src in ['rest', 'task']:
        prm = {k: np.full((30, len(CHMAP)), np.nan) for k in ['offset', 'exponent', 'ap_at10', 'periodic_alpha', 'r2']}
        for s in SUBS:
            e = SPEC[(src, 'mast', s)]
            if e is None: continue
            for c in range(len(CHMAP)):
                ps = e['psd'][c]
                if np.isnan(ps).any() or CHMAP[c] in REFPAIR: continue
                fm = FOOOF(peak_width_limits=[2, 8], max_n_peaks=6, min_peak_height=0.05, aperiodic_mode='fixed', verbose=False)
                fm.fit(freqs, ps, [2, 40])
                off, ex = fm.aperiodic_params_
                ap = off - ex * np.log10(fm.freqs); fl = fm.power_spectrum - ap
                prm['offset'][s, c], prm['exponent'][s, c], prm['r2'][s, c] = off, ex, fm.r_squared_
                prm['ap_at10'][s, c] = off - ex
                prm['periodic_alpha'][s, c] = fl[(fm.freqs >= 8) & (fm.freqs <= 12)].mean()
        FO[src] = prm
        print(f'FOOOF {src}: median R2 = {np.nanmedian(prm["r2"]):.3f}')
        for site, chs in [('all', SCALP), ('F3', ['F3'])]:
            for k in ['offset', 'exponent', 'ap_at10', 'periodic_alpha']:
                ss = [s for s in B.index if s in PR[(src, 'mast')]]
                x = [np.nanmean(prm[k][s, idx(chs)]) for s in ss]
                rows.append(test(x, B.loc[ss, 'lr_log'], B.loc[ss, 'init_perf'], f'FOOOF {src} mast {site} {k}', 5000))
    np.savez(f"{R2}/results/r2_fooof_params.npz", labels=np.array(CHMAP),
             **{f'{src}_{k}': v for src in FO for k, v in FO[src].items()})
    C = pd.DataFrame(rows); C.to_csv(f"{R2}/results/r2_correlations.csv", index=False)
    print(C[C.analysis.str.startswith('FOOOF')].round(3).to_string(index=False))

    # ---------------- channel map (mastoid, 7-12) ----------------
    from statsmodels.stats.multitest import multipletests
    cm = []
    for src in ['rest', 'task']:
        P = PR[(src, 'mast')]; ss = [s for s in B.index if s in P]
        for c, ch in enumerate(CHMAP):
            if ch in REFPAIR: continue
            x = np.array([P[s]['ch'][c] for s in ss]); y = B.loc[ss, 'lr_log'].values; z = B.loc[ss, 'init_perf'].values
            m = ~np.isnan(x)
            if m.sum() < 5: continue
            r, p = stats.pearsonr(x[m], y[m]); pr = pcorr(x[m], y[m], z[m]); n = m.sum()
            pp = 2 * stats.t.sf(abs(pr * np.sqrt((n - 3) / (1 - pr ** 2))), n - 3)
            cm.append(dict(source=src, channel=ch, n=n, r=r, p=p, partial_r=pr, partial_p=pp))
    CM = pd.DataFrame(cm)
    for src in ['rest', 'task']:
        for col in ['p', 'partial_p']:
            mm = CM.source == src
            CM.loc[mm, col.replace('p', 'q', 1) if col == 'p' else 'partial_q'] = multipletests(CM.loc[mm, col], method='fdr_bh')[1]
    CM.to_csv(f"{R2}/results/r2_chanmap.csv", index=False)
    for src in ['rest', 'task']:
        d = CM[CM.source == src]
        print(f'chanmap {src}: r range {d.r.min():.2f}..{d.r.max():.2f}; partial r range {d.partial_r.min():.2f}..{d.partial_r.max():.2f};'
              f' min q {d.q.min():.2f}, min partial q {d.partial_q.min():.2f}; channels with partial p<.05: {list(d[d.partial_p < .05].channel)}')

    # ---------------- subject table ----------------
    T = []
    for s in B.index:
        g = lambda src, ref, k: PR[(src, ref)][s][k] if s in PR[(src, ref)] else np.nan
        fo = lambda k: np.nanmean(FO['rest'][k][s, idx(SCALP)]) if s in PR[('rest', 'mast')] else np.nan
        T.append(dict(dataset='COG-BCI (Hinss 2023, Zenodo 7413650 v4)', subject=f'sub-{s:02d}', lr_log=B.loc[s, 'lr_log'],
                      init_perf=B.loc[s, 'init_perf'], alpha_all_mastoid=g('rest', 'mast', 'all'), alpha_F3_mastoid=g('rest', 'mast', 'F3'),
                      alpha_frontal_mastoid=g('rest', 'mast', 'frontal'), alpha_all_car=g('rest', 'car', 'all'),
                      ap_offset_all=fo('offset'), ap_exponent_all=fo('exponent'), ap_at10_all=fo('ap_at10'),
                      periodic_alpha_all=fo('periodic_alpha'),
                      reference_used='linked near-mastoid (TP7+TP8)/2; TP9 absent (ECG lead), no M1/M2',
                      task_alpha_all_mastoid=g('task', 'mast', 'all'), task_alpha_F3_mastoid=g('task', 'mast', 'F3'),
                      task_alpha_frontal_mastoid=g('task', 'mast', 'frontal'), task_alpha_all_car=g('task', 'car', 'all'),
                      alpha_all_tp10=g('rest', 'tp10', 'all'), n_epochs_rest=g('rest', 'mast', 'n_ep'),
                      n_bad_rest=g('rest', 'mast', 'n_bad'), lin_slope=B.loc[s, 'lin_slope']))
    pd.DataFrame(T).to_csv(f"{R2}/results/subject_table_round2.csv", index=False)

    # ---------------- figures ----------------
    import mne
    T = pd.DataFrame(T)
    fig, ax = plt.subplots(2, 3, figsize=(15, 9))
    for j, (src, col, nm) in enumerate([('rest', 'alpha_all_mastoid', 'Rest EC, all-ch'), ('task', 'task_alpha_all_mastoid', 'MATB task, all-ch')]):
        d = T.dropna(subset=[col])
        rx = resid(d[col].values, d.init_perf.values); ry = resid(d.lr_log.values, d.init_perf.values)
        ax[j, 0].scatter(d[col], d.lr_log); ax[j, 0].set(xlabel=f'{nm} log10 7-12 Hz (TP7/TP8 ref)', ylabel='learning rate r (per ln session)',
                                                          title=f'{nm}: r = {np.corrcoef(d[col], d.lr_log)[0, 1]:.2f}')
        ax[j, 1].scatter(rx, ry); ax[j, 1].set(xlabel='alpha | initial perf', ylabel='learning rate | initial perf',
                                              title=f'partial r = {np.corrcoef(rx, ry)[0, 1]:.2f}')
        chs = list(CM[CM.source == src].channel)
        info = mne.create_info(chs, 500, 'eeg')
        info.set_montage(mne.channels.make_standard_montage('standard_1005'), match_case=False, on_missing='ignore')
        rr = CM[CM.source == src].set_index('channel').loc[chs, 'partial_r'].values
        im, _ = mne.viz.plot_topomap(rr, info, axes=ax[j, 2], show=False, cmap='RdBu_r', vlim=(-.6, .6), contours=4)
        ax[j, 2].set_title(f'{nm}: partial r map (7-12 Hz)'); fig.colorbar(im, ax=ax[j, 2], shrink=.7)
    fig.suptitle('COG-BCI round 2: session-1 alpha (linked TP7/TP8 reference) vs MATB learning rate (r per ln session)')
    fig.tight_layout(); fig.savefig(f"{R2}/figures/r2_primary.png", dpi=110); plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(12, 4.5))
    q = B.lr_log.quantile([1 / 3, 2 / 3]).values
    for j, src in enumerate(['rest', 'task']):
        for ref, ls in [('mast', '-'), ('car', '--')]:
            for grp, colr, nm in [(B.index[B.lr_log <= q[0]], 'tab:blue', 'slow third'), (B.index[B.lr_log >= q[1]], 'tab:red', 'fast third')]:
                M = [np.log10(np.nanmean(SPEC[(src, ref, s)]['psd'][idx(SCALP)], 0)) for s in grp if SPEC[(src, ref, s)] is not None]
                ax[j].plot(freqs[1:], np.mean(M, 0)[1:], ls=ls, color=colr, label=f'{nm}, {ref}')
        ax[j].set(xlabel='Hz', ylabel='log10 power (uV^2/Hz), all-ch mean', title=f'{src}'); ax[j].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(f"{R2}/figures/r2_spectra.png", dpi=110); plt.close(fig)
    print('done')
