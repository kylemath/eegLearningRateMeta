"""Round 2 analysis (PREREG2.md + Amendment 1). Run after r2_forenzo_extract.py.
Primary: day-1 pre-cue (1 s blank gap) absolute log10 7-12 Hz power, linked TP7/TP8 reference (M1/M2 invalid, see
Amendment 1), all-scalp-channel mean; outcome = within-condition PVC = a_cond + r*ln(day); partial r controlling day-1 PVC."""
import glob, json, os, re, warnings, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
import statsmodels.api as sm
warnings.filterwarnings('ignore')
R2 = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R1 = os.path.dirname(R2)
RES, FIG = f"{R2}/results", f"{R2}/figures"; os.makedirs(RES, exist_ok=True); os.makedirs(FIG, exist_ok=True)
NBOOT = int(os.environ.get("NBOOT", 10000))
FRONTAL = ['AF3', 'AF4', 'F3', 'F1', 'FZ', 'F2', 'F4']
REFCH = {'tp': ['TP7', 'TP8'], 'mast': [], 'car': [], 'm1m2': []}
ALWAYS_OUT = ['M1', 'M2', 'CB1', 'CB2']

# ---------------- behaviour (round-1 tables) ----------------
cells = pd.read_csv(f"{R1}/results/cell_pvc.csv")
def fe_slope(g, y='pvc', x='day', mincells=4):
    g = g.dropna(subset=[y]); num = den = 0.0; nc = 0
    for c, gc in g.groupby('cond'):
        if len(gc) < 2: continue
        xx = gc[x].values.astype(float); yy = gc[y].values.astype(float)
        num += np.sum((xx - xx.mean()) * (yy - yy.mean())); den += np.sum((xx - xx.mean()) ** 2); nc += 1
    return num / den if (nc >= mincells and den > 0) else np.nan
B = {}
for s, g in cells.groupby('subj'):
    g = g.copy(); g['logday'] = np.log(g.day)
    B[s] = dict(lr_log=fe_slope(g, x='logday'), slope_lin=fe_slope(g), init_perf=g[g.day == 1].pvc.mean(),
                n_cells=int(g.pvc.notna().sum()))
B = pd.DataFrame(B).T
r1 = pd.read_csv(f"{R1}/results/subject_table_full.csv", index_col=0)
chk = np.nanmax(np.abs(B.loc[r1.index, 'lr_log'].values - r1.slope_log.values))
print('check lr_log vs round-1 slope_log, max abs diff =', chk)

# ---------------- EEG ----------------
def robz(x): m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)); return (x - m) / (s if s > 0 else 1)
SUBJ = sorted(int(re.findall(r'Subject(\d+)', f)[0]) for f in glob.glob(f"{R2}/feats/Subject*.npz"))
FE = {}
def load(s):
    if s not in FE:
        z = np.load(f"{R2}/feats/Subject{s:02d}.npz", allow_pickle=True)
        FE[s] = {k: z[k] for k in z.files}; FE[s]['runinfo'] = json.loads(str(z['runinfo']))
    return FE[s]
LAB = [str(l) for l in load(SUBJ[0])['labels']]; IX = {c: i for i, c in enumerate(LAB)}

def spectrum(s, src='iti', ref='tp'):
    """channel x 41 mean spectrum with round-1 channel/trial rejection; returns spec, badch mask, n units"""
    d = load(s); ri = d['runinfo']
    key = f'{src}_{"mast" if ref == "m1m2" else ref}'
    excl = np.array([c in ALWAYS_OUT + REFCH[ref] for c in LAB])
    cnt = np.zeros(64)
    for r in ri:
        for c in r['noisy']: cnt[c] += 1
    badch = (cnt > len(ri) / 2) & ~excl
    if src == 'iti':
        P = d[key].reshape(-1, 64, 41).astype(float); P = P[~np.isnan(P).any((1, 2))]
        lb = np.log10(P[:, :, 1:41].mean(-1))
        badch |= (robz(np.where(excl, np.nan, np.median(lb, 0))) > 3) & ~excl
        use = ~badch & ~excl
        ok = np.abs(robz(lb[:, use].mean(1))) < 3
        spec = P[ok].mean(0); n = int(ok.sum())
    else:
        w = np.array([r['n_seg'] for r in ri], float)
        P = d[key].astype(float)
        lb = np.log10(np.einsum('r,rcf->cf', w, P)[:, 1:41].mean(-1) / w.sum())
        badch |= (robz(np.where(excl, np.nan, lb)) > 3) & ~excl
        spec = np.einsum('r,rcf->cf', w, P) / w.sum(); n = int(w.sum())
    spec[badch | excl] = np.nan
    return spec, badch, n

def alpha_ch(spec, lo=7, hi=12): return np.log10(spec[:, lo:hi + 1].mean(-1))
def roi(v, chs): return np.nanmean(v[[IX[c] for c in chs]])
ALL = lambda ref: [c for c in LAB if c not in ALWAYS_OUT + REFCH[ref]]

rows = {}; SPEC = {}
for s in SUBJ:
    d = load(s); ri = d['runinfo']
    row = {}
    nz = np.zeros(64)
    for r in ri:
        for c in r['noisy']: nz[c] += 1
    tp_bad = (nz[IX['TP7']] > len(ri) / 2) or (nz[IX['TP8']] > len(ri) / 2)
    row['reference_used'] = 'recorded (TP7/TP8 noisy)' if tp_bad else 'linked TP7/TP8 (M1/M2 invalid)'
    for src in ('iti', 'cont'):
        for ref in ('tp', 'car', 'm1m2'):
            sp, bad, n = spectrum(s, src, ref); SPEC[(s, src, ref)] = sp
            a = alpha_ch(sp)
            row[f'{src}_{ref}_all'] = roi(a, ALL(ref)); row[f'{src}_{ref}_F3'] = a[IX['F3']]
            row[f'{src}_{ref}_frontal'] = roi(a, FRONTAL); row[f'{src}_{ref}_nbad'] = int(bad.sum()); row[f'{src}_{ref}_n'] = n
    dg = pd.DataFrame([r['diag'] for r in ri]).median()
    for k, v in dg.items(): row[f'diag_{k}'] = v
    row['m1_flag_runs'] = int(nz[IX['M1']]); row['m2_flag_runs'] = int(nz[IX['M2']])
    row['tp7_flag_runs'] = int(nz[IX['TP7']]); row['tp8_flag_runs'] = int(nz[IX['TP8']])
    rows[s] = row
E = pd.DataFrame(rows).T
D = B.join(E, how='inner')
for c in D.columns:
    if c != 'reference_used': D[c] = D[c].astype(float)
print('n subjects with EEG + behaviour:', len(D), '; lr_log available:', D.lr_log.notna().sum())

# ---------------- stats ----------------
rng = np.random.default_rng(2012)
def resid(a, z): X = sm.add_constant(z); return a - X @ np.linalg.lstsq(X, a, rcond=None)[0]
def partial(x, y, z): return np.corrcoef(resid(x, z), resid(y, z))[0, 1]
def test(x, y, z, label, nboot=NBOOT):
    x, y, z = map(lambda v: np.asarray(v, float), (x, y, z)); m = ~(np.isnan(x) | np.isnan(y) | np.isnan(z))
    x, y, z = x[m], y[m], z[m]; n = len(x)
    r, p = stats.pearsonr(x, y); rho, prho = stats.spearmanr(x, y)
    pr = partial(x, y, z); t = pr * np.sqrt((n - 3) / (1 - pr ** 2)); pp = 2 * stats.t.sf(abs(t), n - 3)
    idx = rng.integers(0, n, (nboot, n))
    br = np.array([np.corrcoef(x[i], y[i])[0, 1] for i in idx]); bp = np.array([partial(x[i], y[i], z[i]) for i in idx])
    return dict(analysis=label, n=n, partial_r=pr, partial_p=pp, partial_lo=np.nanpercentile(bp, 2.5), partial_hi=np.nanpercentile(bp, 97.5),
                r=r, p=p, r_lo=np.nanpercentile(br, 2.5), r_hi=np.nanpercentile(br, 97.5), rho=rho, p_rho=prho)

out = []
out.append(test(D.iti_tp_all, D.lr_log, D.init_perf, 'PRIMARY all-channel 7-12 Hz, pre-cue, linked TP7/TP8 ref'))
for roi_ in ('F3', 'frontal'):
    out.append(test(D[f'iti_tp_{roi_}'], D.lr_log, D.init_perf, f'pre-cue, TP7/TP8 ref, {roi_}'))
for src, sl in (('cont', 'whole-run continuous'), ('iti', 'pre-cue')):
    for ref, rl in (('tp', 'TP7/TP8'), ('car', 'CAR'), ('m1m2', 'literal (M1+M2)/2')):
        if src == 'iti' and ref == 'tp': continue
        for roi_ in ('all', 'F3', 'frontal'):
            out.append(test(D[f'{src}_{ref}_{roi_}'], D.lr_log, D.init_perf, f'EXPL {sl}, {rl} ref, {roi_}'))
out.append(test(D.iti_tp_all, D.slope_lin, D.init_perf, 'SENS primary predictor vs linear-day slope'))
out.append(test(D.cont_tp_all, D.slope_lin, D.init_perf, 'SENS whole-run predictor vs linear-day slope'))
for nm, v in (('primary predictor vs init_perf', (D.iti_tp_all, D.init_perf)), ('init_perf vs lr_log', (D.init_perf, D.lr_log))):
    x, y = v; r, p = stats.pearsonr(x, y); out.append(dict(analysis=f'DESC {nm}', n=len(x), r=r, p=p))
x, y = D.iti_tp_all, D.cont_tp_all; r, p = stats.pearsonr(x, y); out.append(dict(analysis='DESC pre-cue vs whole-run all-ch alpha (TP ref)', n=len(x), r=r, p=p))

# ---------------- FOOOF (pre-cue, TP ref) ----------------
from fooof import FOOOF
freqs = np.arange(41.)
FP = {k: np.full((len(D), 64), np.nan) for k in ('offset', 'exponent', 'ap10', 'per_alpha', 'r2')}
for i, s in enumerate(D.index):
    sp = SPEC[(int(s), 'iti', 'tp')]
    for c in range(64):
        if np.isnan(sp[c]).any(): continue
        fm = FOOOF(peak_width_limits=[2, 8], max_n_peaks=6, min_peak_height=0.05, aperiodic_mode='fixed', verbose=False)
        fm.fit(freqs, sp[c], [2, 40])
        if not fm.has_model: continue
        off, ex = fm.aperiodic_params_; ap = off - ex * np.log10(fm.freqs)
        FP['offset'][i, c], FP['exponent'][i, c], FP['r2'][i, c] = off, ex, fm.r_squared_
        FP['ap10'][i, c] = off - ex * np.log10(10)
        FP['per_alpha'][i, c] = (fm.power_spectrum - ap)[(fm.freqs >= 8) & (fm.freqs <= 12)].mean()
allix = [IX[c] for c in ALL('tp')]
for k in ('offset', 'exponent', 'ap10', 'per_alpha'):
    D[f'fooof_{k}_all'] = np.nanmean(FP[k][:, allix], 1); D[f'fooof_{k}_F3'] = FP[k][:, IX['F3']]
    for roi_ in ('all', 'F3'):
        out.append(test(D[f'fooof_{k}_{roi_}'], D.lr_log, D.init_perf, f'EXPL FOOOF {k}, {roi_} (pre-cue, TP ref)'))
print('FOOOF median R2', np.nanmedian(FP['r2']).round(3))

R = pd.DataFrame(out); R.to_csv(f"{RES}/correlations_round2.csv", index=False)
pd.set_option('display.width', 260, 'display.max_colwidth', 70)
print(R.round(3).to_string())

# ---------------- channel map (pre-cue, TP ref) ----------------
A = np.array([alpha_ch(SPEC[(int(s), 'iti', 'tp')]) for s in D.index])
y, z = D.lr_log.values.astype(float), D.init_perf.values.astype(float)
cm = []
for c in ALL('tp'):
    a = A[:, IX[c]]; m = ~np.isnan(a)
    if m.sum() < 10: continue
    r, p = stats.pearsonr(a[m], y[m]); pr = partial(a[m], y[m], z[m]); n = m.sum()
    pp = 2 * stats.t.sf(abs(pr * np.sqrt((n - 3) / (1 - pr ** 2))), n - 3)
    cm.append(dict(ch=c, n=n, r=r, p=p, partial_r=pr, partial_p=pp))
CM = pd.DataFrame(cm)
def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = p[o] * len(p) / (np.arange(len(p)) + 1); q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(len(p)); out[o] = np.minimum(q, 1); return out
CM['q_r'] = bh(CM.p); CM['q_partial'] = bh(CM.partial_p); CM.to_csv(f"{RES}/chanmap_round2_tp.csv", index=False)
print('chanmap: r range', CM.r.min().round(2), CM.r.max().round(2), 'min q', CM.q_r.min().round(3),
      '| partial range', CM.partial_r.min().round(2), CM.partial_r.max().round(2), 'min q', CM.q_partial.min().round(3))

# ---------------- subject table ----------------
T = pd.DataFrame(dict(dataset='forenzo2023', subject=[f'Subject{int(s):02d}' for s in D.index], lr_log=D.lr_log.values,
                      init_perf=D.init_perf.values, alpha_all_mastoid=D.iti_tp_all.values, alpha_F3_mastoid=D.iti_tp_F3.values,
                      alpha_frontal_mastoid=D.iti_tp_frontal.values, alpha_all_car=D.iti_car_all.values,
                      ap_offset_all=D.fooof_offset_all.values, ap_exponent_all=D.fooof_exponent_all.values,
                      ap_at10_all=D.fooof_ap10_all.values, periodic_alpha_all=D.fooof_per_alpha_all.values,
                      reference_used=D.reference_used.values))
extra = ['iti_m1m2_all', 'iti_m1m2_F3', 'iti_m1m2_frontal', 'iti_car_F3', 'iti_car_frontal', 'cont_tp_all', 'cont_tp_F3',
         'cont_tp_frontal', 'cont_car_all', 'cont_m1m2_all', 'slope_lin', 'fooof_offset_F3', 'fooof_exponent_F3', 'fooof_ap10_F3',
         'fooof_per_alpha_F3', 'iti_tp_n', 'iti_tp_nbad', 'cont_tp_n', 'm1_flag_runs', 'm2_flag_runs', 'tp7_flag_runs', 'tp8_flag_runs'] + \
        [c for c in D.columns if c.startswith('diag_')]
for c in extra: T[c] = D[c].values
T = T.rename(columns={'iti_m1m2_all': 'alpha_all_m1m2', 'iti_m1m2_F3': 'alpha_F3_m1m2', 'iti_m1m2_frontal': 'alpha_frontal_m1m2',
                      'iti_car_F3': 'alpha_F3_car', 'iti_car_frontal': 'alpha_frontal_car'})
T.to_csv(f"{RES}/subject_table_round2.csv", index=False)

# ---------------- figures ----------------
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
def pscat(a, x, y, z, ttl, xl):
    rx, ry = resid(np.asarray(x, float), np.asarray(z, float)), resid(np.asarray(y, float), np.asarray(z, float))
    a.scatter(rx, ry, c='#2a6fdb', s=30); b = np.polyfit(rx, ry, 1); xx = np.linspace(rx.min(), rx.max(), 10); a.plot(xx, np.polyval(b, xx), c='k', lw=1)
    a.set(title=ttl, xlabel=xl + ' (resid. on day-1 PVC)', ylabel='learning rate r (resid. on day-1 PVC)')
p0 = R.iloc[0]
pscat(ax[0], D.iti_tp_all, D.lr_log, D.init_perf, f"Primary: pre-cue, TP7/TP8 ref, all ch\npartial r={p0.partial_r:.2f}, p={p0.partial_p:.2f}", 'log10 7-12 Hz')
pc = R[R.analysis == 'EXPL whole-run continuous, TP7/TP8 ref, all'].iloc[0]
pscat(ax[1], D.cont_tp_all, D.lr_log, D.init_perf, f"Whole-run day-1, TP7/TP8 ref, all ch\npartial r={pc.partial_r:.2f}, p={pc.partial_p:.2f}", 'log10 7-12 Hz')
ax[2].scatter(D.iti_tp_all, D.lr_log, c='#2a6fdb', s=30)
ax[2].set(title=f"Simple: r={p0.r:.2f}, p={p0.p:.2f}", xlabel='log10 7-12 Hz (pre-cue, all ch)', ylabel='learning rate r (PVC per ln day)')
fig.suptitle('Forenzo 2023 round 2 (2012 protocol), n = %d' % len(D)); fig.tight_layout(); fig.savefig(f"{FIG}/primary_scatter_round2.png", dpi=120); plt.close(fig)
try:
    import mne
    info = mne.create_info(list(CM.ch), 1000, 'eeg'); info.set_montage(mne.channels.make_standard_montage('standard_1005'), match_case=False, on_missing='ignore')
    fig, ax = plt.subplots(1, 2, figsize=(9, 4.2))
    for a, col, t in ((ax[0], 'r', 'simple r'), (ax[1], 'partial_r', 'partial r | day-1 PVC')):
        im, _ = mne.viz.plot_topomap(CM[col].values, info, axes=a, show=False, cmap='RdBu_r', vlim=(-.6, .6), contours=4)
        a.set_title(f'{t}\n7-12 Hz pre-cue, TP7/TP8 ref')
    fig.colorbar(im, ax=ax, shrink=.7); fig.savefig(f"{FIG}/chanmap_round2.png", dpi=120); plt.close(fig)
except Exception as e: print('topomap failed', e)
# grand-average spectra by reference
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for j, src in enumerate(('iti', 'cont')):
    for ref, col in (('tp', 'C0'), ('car', 'C1'), ('m1m2', 'C3')):
        S = np.array([np.nanmean(np.log10(SPEC[(int(s), src, ref)][[IX[c] for c in ALL(ref)]]), 0) for s in D.index])
        ax[j].plot(freqs[1:], S.mean(0)[1:], col, label=ref)
    ax[j].set(title=f'{src}: grand-mean all-channel log10 spectrum', xlabel='Hz', ylabel='log10 µV²/Hz'); ax[j].legend()
fig.tight_layout(); fig.savefig(f"{FIG}/spectra_by_reference.png", dpi=120); plt.close(fig)
print(T[['subject', 'lr_log', 'init_perf', 'alpha_all_mastoid', 'alpha_all_car', 'alpha_all_m1m2', 'reference_used']].round(3).to_string())
print(D[[c for c in D.columns if c.startswith('diag_')] + ['m1_flag_runs', 'm2_flag_runs', 'tp7_flag_runs', 'tp8_flag_runs']].describe().round(2).to_string())
