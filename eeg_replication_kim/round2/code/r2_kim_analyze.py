"""Round 2 analysis per PREREG2.md (KIM-2022 team, PROTOCOL2012_SPEC.md).
Inputs: round2/feats/*.npz (r2_kim_extract.py), ../results/run_pvc.csv (round-1 behaviour, reused).
Outputs: round2/results/*, round2/figures/*"""
import glob, os, re, warnings, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
warnings.filterwarnings('ignore')
R2 = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R1 = os.path.dirname(R2)
F = f"{R2}/feats"; RES = f"{R2}/results"; FIG = f"{R2}/figures"
os.makedirs(RES, exist_ok=True); os.makedirs(FIG, exist_ok=True)
NBOOT, NPERM = 10000, 5000
REF_LABEL = 'linked TP7/TP8 (M1/M2 not recorded)'
FRONTAL = ['AF3', 'AF4', 'F3', 'F1', 'FZ', 'F2', 'F4']
BANDS = {'a712': (7, 12), 'a812': (8, 12)}
LOG = []
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); LOG.append(s)

# ------------------------------------------------ behaviour ------------------------------------------------
beh = pd.read_csv(f"{R1}/results/run_pvc.csv")
OUT = {}
for s, g in beh.groupby('subj'):
    g = g[g.reliable].sort_values('run_global')
    sess = set(g.sess); y = g.pvc.values; d = dict(sessions=''.join(map(str, sorted(sess))), n_valid=int(np.isfinite(y).sum()))
    if sess == {1, 2}:
        x = g.run_global.values.astype(float)
    else:  # single-session subjects: 12-run ln slope (sensitivity only)
        x = g.run_in_sess.values.astype(float)
    m = np.isfinite(y)
    X = np.column_stack([np.ones(m.sum()), np.log(x[m])])
    d['lr_log'] = np.linalg.lstsq(X, y[m], rcond=None)[0][1]
    Xt = np.column_stack([X, (g.task.values[m] == 'UD').astype(float)])
    d['lr_log_task'] = np.linalg.lstsq(Xt, y[m], rcond=None)[0][1]
    d['init_perf'] = np.nanmean(y[:6])
    d['primary_beh'] = (sess == {1, 2}) and d['n_valid'] >= 18
    OUT[s] = d
O = pd.DataFrame(OUT).T
O.index.name = 'subj'

# ------------------------------------------------ predictors -----------------------------------------------
def robz(x):
    m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)); return (x - m) / s


def clean(P):
    """units x ch x 41 -> (good-unit mean spectrum ch x 41, badch mask, n_units). Round-1/Stieger rejection."""
    P = P[~np.isnan(P).any((1, 2))].astype(float)
    lb = np.log10(P[:, :, 1:41].mean(-1))
    badch = robz(np.median(lb, 0)) > 3
    ok = np.abs(robz(lb[:, ~badch].mean(1))) < 3
    return P[ok].mean(0), badch, int(ok.sum())


LAB = None; SPEC = {}; BAD = {}; NU = {}; RAWBAD = {}
for f in sorted(glob.glob(f"{F}/S*_*.npz")):
    s = int(re.findall(r'S(\d+)_', f)[0]); z = np.load(f, allow_pickle=True)
    LAB = [str(l) for l in z['labels']]
    src = 'rest' if 'Resting' in f else 'iti'
    for ref in ('mast', 'car', 'raw'):
        spec, bad, n = clean(z[f'{src}_{ref}'])
        if ref == 'mast':  # TP7/TP8 are the reference: exclude them as channels
            bad = bad.copy()
        SPEC[(s, src, ref)] = spec; BAD[(s, src, ref)] = bad; NU[(s, src, ref)] = n
    RAWBAD[(s, src)] = BAD[(s, src, 'raw')][[LAB.index('TP7'), LAB.index('TP8')]].any()
ALL = [c for c in LAB if c not in ('TP7', 'TP8', 'CB1', 'CB2')]
assert len(ALL) == 58
IX = {'all': [LAB.index(c) for c in ALL], 'F3': [LAB.index('F3')], 'frontal': [LAB.index(c) for c in FRONTAL]}


def chan_band(s, src, ref, band='a712'):
    lo, hi = BANDS[band]; sp = SPEC[(s, src, ref)]
    v = np.log10(sp[:, lo:hi + 1].mean(-1)); v[BAD[(s, src, ref)]] = np.nan; return v


rows = []
for s in sorted(O.index):
    r = dict(dataset='Kim2022', subject=f'S{s:02d}', subj=s, lr_log=O.loc[s, 'lr_log'], init_perf=O.loc[s, 'init_perf'],
             lr_log_task=O.loc[s, 'lr_log_task'], primary=bool(O.loc[s, 'primary_beh']) and (s, 'rest', 'mast') in SPEC,
             sessions=O.loc[s, 'sessions'], reference_used=REF_LABEL)
    for src in ('rest', 'iti'):
        if (s, src, 'mast') not in SPEC: continue
        sfx = '' if src == 'rest' else '_iti'
        for ref, rn in (('mast', 'mastoid'), ('car', 'car'), ('raw', 'rawref')):
            for band in BANDS:
                v = chan_band(s, src, ref, band); bs = '' if band == 'a712' else '_812'
                for roi in IX:
                    r[f'alpha_{roi}_{rn}{bs}{sfx}'] = np.nanmean(v[IX[roi]])
        r[f'n_epochs{sfx}'] = NU[(s, src, 'mast')]; r[f'n_badch_mast{sfx}'] = int(BAD[(s, src, 'mast')][IX['all']].sum())
        r[f'refchan_bad{sfx}'] = bool(RAWBAD[(s, src)])
    rows.append(r)
T = pd.DataFrame(rows)

# ------------------------------------------------ FOOOF (rest, mastoid) ------------------------------------
from fooof import FOOOF
freqs = np.arange(41.0)
FP = {}
for s in T.subj:
    if (s, 'rest', 'mast') not in SPEC: continue
    sp = SPEC[(s, 'rest', 'mast')]; bad = BAD[(s, 'rest', 'mast')]
    par = np.full((62, 5), np.nan)
    for c in IX['all']:
        if bad[c]: continue
        fm = FOOOF(peak_width_limits=[2, 8], max_n_peaks=6, min_peak_height=0.05, aperiodic_mode='fixed', verbose=False)
        fm.fit(freqs, sp[c], [2, 40])
        off, ex = fm.aperiodic_params_
        ap = off - ex * np.log10(fm.freqs); fl = fm.power_spectrum - ap
        par[c] = [off, ex, off - ex * np.log10(10), fl[(fm.freqs >= 8) & (fm.freqs <= 12)].mean(), fm.r_squared_]
    FP[s] = par
for k, nm in enumerate(['ap_offset', 'ap_exponent', 'ap_at10', 'periodic_alpha', 'fooof_r2']):
    for roi in ('all', 'F3'):
        T[f'{nm}_{roi}'] = [np.nanmean(FP[s][IX[roi], k]) if s in FP else np.nan for s in T.subj]

# ------------------------------------------------ stats -----------------------------------------------------
rng = np.random.default_rng(2012)


def resid(y, z):
    X = np.column_stack([np.ones(len(z)), z]); return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]


def pcorr(x, y, z):
    return np.corrcoef(resid(x, z), resid(y, z))[0, 1]


def test(x, y, z, nboot=NBOOT):
    m = np.isfinite(x) & np.isfinite(y) & np.isfinite(z); x, y, z = x[m], y[m], z[m]; n = m.sum()
    r, p = stats.pearsonr(x, y)
    pr = pcorr(x, y, z); t = pr * np.sqrt((n - 3) / (1 - pr ** 2)); pp = 2 * stats.t.sf(abs(t), n - 3)
    B = rng.integers(0, n, (nboot, n)); br, bp = np.empty(nboot), np.empty(nboot)
    for i, b in enumerate(B):
        br[i] = np.corrcoef(x[b], y[b])[0, 1]; bp[i] = pcorr(x[b], y[b], z[b])
    rho = stats.spearmanr(x, y)[0]
    return dict(n=int(n), partial_r=pr, partial_p=pp, partial_lo=np.nanpercentile(bp, 2.5), partial_hi=np.nanpercentile(bp, 97.5),
                r=r, p=p, r_lo=np.nanpercentile(br, 2.5), r_hi=np.nanpercentile(br, 97.5), spearman=rho)


P = T[T.primary].copy()
say(f'Primary sample n = {len(P)}; subjects: {", ".join(P.subject)}')
say(f'Excluded: {", ".join(T[~T.primary].subject)}')
say(f'lr_log mean {P.lr_log.mean():.2f} (SD {P.lr_log.std():.2f}), t-test vs 0 p = {stats.ttest_1samp(P.lr_log, 0).pvalue:.4f}; '
    f'init_perf mean {P.init_perf.mean():.1f}; r(lr_log, init_perf) = {stats.pearsonr(P.lr_log, P.init_perf)[0]:.3f}')
say(f'r(lr_log, round-1 linear slope check later); n epochs rest mean {P.n_epochs.mean():.1f}; '
    f'bad scalp chans (mast) mean {P.n_badch_mast.mean():.2f}; ref chan flagged in raw: {P.refchan_bad.sum()} subjects')

C = []
def add(label, xcol, ycol='lr_log', data=None, tier='', nboot=NBOOT):
    D = P if data is None else data
    d = test(D[xcol].values.astype(float), D[ycol].values.astype(float), D.init_perf.values.astype(float), nboot)
    d.update(tier=tier, analysis=label, predictor=xcol, outcome=ycol); C.append(d); return d


prim = add('PRIMARY rest 7-12 Hz all-channel, linked TP7/TP8', 'alpha_all_mastoid', tier='primary')
for roi, nm in (('F3', 'F3'), ('frontal', 'frontal ROI')):
    add(f'rest 7-12 Hz {nm}, linked TP7/TP8', f'alpha_{roi}_mastoid', tier='secondary')
for roi, nm in (('all', 'all-channel'), ('F3', 'F3'), ('frontal', 'frontal ROI')):
    add(f'session-1 ITI 7-12 Hz {nm}, linked TP7/TP8', f'alpha_{roi}_mastoid_iti', tier='secondary')
for src, sfx in (('rest', ''), ('ITI', '_iti')):
    for roi, nm in (('all', 'all-channel'), ('F3', 'F3'), ('frontal', 'frontal ROI')):
        add(f'{src} 7-12 Hz {nm}, average reference', f'alpha_{roi}_car{sfx}', tier='exploratory: CAR')
for src, sfx in (('rest', ''), ('ITI', '_iti')):
    for roi in ('all', 'frontal'):
        add(f'{src} 7-12 Hz {roi}, recorded reference', f'alpha_{roi}_rawref{sfx}', tier='exploratory: raw ref')
for nm, lab in (('ap_offset', 'aperiodic offset'), ('ap_exponent', 'aperiodic exponent'), ('ap_at10', 'aperiodic power at 10 Hz'),
                ('periodic_alpha', 'periodic alpha 8-12 Hz')):
    for roi in ('all', 'F3'):
        add(f'FOOOF rest mastoid: {lab}, {roi}', f'{nm}_{roi}', tier='exploratory: FOOOF')
# sensitivity
add('SENS: primary predictor vs lr_log with task term', 'alpha_all_mastoid', 'lr_log_task', tier='sensitivity')
add('SENS: rest 8-12 Hz all-channel mastoid', 'alpha_all_mastoid_812', tier='sensitivity')
add('SENS: rest 8-12 Hz frontal mastoid', 'alpha_frontal_mastoid_812', tier='sensitivity')
Pn = P[~P.refchan_bad]
add(f'SENS: excl. subjects with TP7/TP8 flagged bad (n={len(Pn)})', 'alpha_all_mastoid', data=Pn, tier='sensitivity')
Tall = T[T.alpha_all_mastoid.notna() & T.lr_log.notna() & (T.sessions != '')]
add(f'SENS: incl. single-session subjects (12-run ln slope; n={len(Tall)})', 'alpha_all_mastoid', data=Tall, tier='sensitivity')
CC = pd.DataFrame(C)[['tier', 'analysis', 'n', 'partial_r', 'partial_lo', 'partial_hi', 'partial_p', 'r', 'r_lo', 'r_hi', 'p', 'spearman', 'predictor', 'outcome']]
CC.to_csv(f'{RES}/correlations_round2.csv', index=False)
pd.set_option('display.width', 250)
say(CC.drop(columns=['predictor', 'outcome']).round(3).to_string(index=False))

# predictor intercorrelations
pc = ['alpha_all_mastoid', 'alpha_F3_mastoid', 'alpha_frontal_mastoid', 'alpha_all_car', 'alpha_frontal_car', 'alpha_all_mastoid_iti',
      'ap_offset_all', 'ap_exponent_all', 'ap_at10_all', 'periodic_alpha_all', 'init_perf', 'lr_log']
say('\nPredictor intercorrelations (primary sample):\n' + P[pc].astype(float).corr().round(2).to_string())
r1 = pd.read_csv(f'{R1}/results/subject_table.csv').set_index('subject')
say(f"r(lr_log, round-1 linear slope) = {np.corrcoef(P.lr_log.astype(float), r1.loc[P.subject, 'slope'].astype(float))[0, 1]:.3f}; "
    f"r(alpha_frontal_car 8-12, round-1 frontal_alpha) = {np.corrcoef(P.alpha_frontal_car_812, r1.loc[P.subject, 'frontal_alpha'])[0, 1]:.4f} (should be ~1)")
say(f"median FOOOF R2 (all-chan mean) = {P.fooof_r2_all.median():.3f}")

# ------------------------------------------------ channel maps ------------------------------------------------
y = P.lr_log.values.astype(float); z = P.init_perf.values.astype(float); ry = resid(y, z)
MAPS = {}
for src in ('rest', 'iti'):
    X = np.array([chan_band(s, src, 'mast') for s in P.subj])[:, IX['all']]
    Xf = np.where(np.isnan(X), np.nanmean(X, 0), X)  # mean-impute rare bad channels for the map
    simple = np.array([stats.pearsonr(Xf[:, c], y)[0] for c in range(Xf.shape[1])])
    part = np.array([np.corrcoef(resid(Xf[:, c], z), ry)[0, 1] for c in range(Xf.shape[1])])
    n = len(y); t = part * np.sqrt((n - 3) / (1 - part ** 2)); pp = 2 * stats.t.sf(abs(t), n - 3)
    q = stats.false_discovery_control(pp) if hasattr(stats, 'false_discovery_control') else None
    if q is None:
        o = np.argsort(pp); qq = pp[o] * len(pp) / (np.arange(len(pp)) + 1); qq = np.minimum.accumulate(qq[::-1])[::-1]; q = np.empty_like(qq); q[o] = np.minimum(qq, 1)
    Xr = np.column_stack([resid(Xf[:, c], z) for c in range(Xf.shape[1])]); Xr = (Xr - Xr.mean(0)) / Xr.std(0)
    mx = np.empty(NPERM)
    for i in range(NPERM):
        yp = rng.permutation(ry); yp = (yp - yp.mean()) / yp.std(); mx[i] = np.abs(np.einsum('ij,i->j', Xr, yp) / n).max()
    pmax = np.array([(mx >= abs(v)).mean() for v in part])
    M = pd.DataFrame(dict(channel=ALL, r=simple, partial_r=part, partial_p=pp, fdr_q=q, maxperm_p=pmax))
    M.to_csv(f'{RES}/chanmap_{src}_mastoid_a712.csv', index=False); MAPS[src] = M
    b = M.iloc[M.partial_r.abs().argmax()]
    say(f'\nChannel map {src} (mastoid, 7-12 Hz): partial r range {part.min():.2f}..{part.max():.2f}; mean {part.mean():.2f}; '
        f'max |partial r| at {b.channel} = {b.partial_r:.2f} (p={b.partial_p:.3f}, q={b.fdr_q:.2f}, maxperm p={b.maxperm_p:.3f}); '
        f'channels p<.05: {(pp < .05).sum()}/58; min q = {q.min():.2f}; simple r range {simple.min():.2f}..{simple.max():.2f}')

# ------------------------------------------------ outputs ------------------------------------------------
cols = ['dataset', 'subject', 'lr_log', 'init_perf', 'alpha_all_mastoid', 'alpha_F3_mastoid', 'alpha_frontal_mastoid', 'alpha_all_car',
        'ap_offset_all', 'ap_exponent_all', 'ap_at10_all', 'periodic_alpha_all', 'reference_used']
extra = [c for c in T.columns if c not in cols and c != 'subj']
T[cols + extra].to_csv(f'{RES}/subject_table_round2.csv', index=False)

# figures
import mne
info = mne.create_info(ALL, 1000, 'eeg'); info.set_montage(mne.channels.make_standard_montage('standard_1005'), match_case=False)
fig, ax = plt.subplots(2, 3, figsize=(15, 9.5))
for j, (col, nm) in enumerate([('alpha_all_mastoid', 'Rest, all-channel (PRIMARY)'), ('alpha_F3_mastoid', 'Rest, F3'),
                               ('alpha_all_mastoid_iti', 'Session-1 ITI, all-channel')]):
    a = ax[0, j]; x = P[col].values.astype(float); mk = np.isfinite(x)
    xr, yr = resid(x[mk], z[mk]), resid(y[mk], z[mk])
    a.scatter(xr, yr, c='C0', s=35)
    bb = np.polyfit(xr, yr, 1); xx = np.linspace(xr.min(), xr.max(), 2); a.plot(xx, np.polyval(bb, xx), 'C3')
    d = CC[CC.predictor == col].iloc[0]
    a.set(title=f'{nm}\npartial r = {d.partial_r:.2f} [{d.partial_lo:.2f}, {d.partial_hi:.2f}], p = {d.partial_p:.3f}; simple r = {d.r:.2f}',
          xlabel='7-12 Hz log10 power | init perf (residual)', ylabel='learning rate r (ln run) | init perf (residual)')
    a.title.set_fontsize(9)
for j, (src, kind) in enumerate([('rest', 'partial_r'), ('rest', 'r'), ('iti', 'partial_r')]):
    a = ax[1, j]; M = MAPS[src]
    im, _ = mne.viz.plot_topomap(M[kind].values, info, axes=a, show=False, cmap='RdBu_r', vlim=(-.6, .6), contours=4)
    a.set_title(f'{src.upper()} 7-12 Hz, linked TP7/TP8: {"partial" if kind == "partial_r" else "simple"} r\nrange {M[kind].min():.2f} to {M[kind].max():.2f}', fontsize=9)
fig.colorbar(im, ax=ax[1, :], shrink=.6).set_label('r with learning rate')
fig.suptitle(f'Kim 2022 round 2 (2012 protocol): session-1 alpha vs log learning rate, n = {len(P)}', fontsize=12)
fig.savefig(f'{FIG}/round2_primary.png', dpi=110, bbox_inches='tight'); plt.close(fig)

# spectra & r-by-frequency figure (mastoid vs CAR)
fig, ax = plt.subplots(1, 3, figsize=(15, 4.5))
for ref, col in (('mast', 'C3'), ('car', 'C0')):
    S = np.array([np.log10(np.nanmean(np.where(BAD[(s, 'rest', ref)][:, None], np.nan, SPEC[(s, 'rest', ref)])[IX['all']], 0)) for s in P.subj])
    ax[0].plot(freqs[1:], S.mean(0)[1:], col, label=ref)
    rr = [pcorr(S[:, k], y, z) for k in range(1, 41)]; ax[1].plot(freqs[1:], rr, col, label=ref)
ax[0].set(xlabel='Hz', ylabel='log10 power (all-channel mean)', title='Rest spectra'); ax[0].legend()
ax[1].axhline(0, c='k', lw=.6); ax[1].axvspan(7, 12, color='0.9'); ax[1].set(xlabel='Hz', ylabel='partial r with lr_log', title='Partial r by frequency (all-channel)'); ax[1].legend()
d = CC[CC.tier == 'exploratory: FOOOF']
ax[2].errorbar(d.partial_r, np.arange(len(d)), xerr=[d.partial_r - d.partial_lo, d.partial_hi - d.partial_r], fmt='o')
ax[2].set_yticks(np.arange(len(d))); ax[2].set_yticklabels([a.replace('FOOOF rest mastoid: ', '') for a in d.analysis], fontsize=8)
ax[2].axvline(0, c='k', lw=.6); ax[2].set(xlabel='partial r (95% CI)', title='FOOOF parameters')
fig.tight_layout(); fig.savefig(f'{FIG}/round2_spectra_fooof.png', dpi=110); plt.close(fig)
open(f'{RES}/analysis_round2_stdout.txt', 'w').write('\n'.join(LOG))
say('done')
