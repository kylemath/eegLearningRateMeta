"""Exploratory (PI question, post hoc): is the session-1 power -> learning-slope effect in Wang 2026 driven by
(a) a flat broadband shift (aperiodic OFFSET), (b) a change in the 1/f slope (aperiodic EXPONENT), or
(c) frequency-specific (periodic) alpha above the 1/f background?
Spectral parameterization (FOOOF 1.1; Donoghue et al. 2020) per subject x channel on the session-1 spectra from
results/subject_spectra_sess01run01.npz (sess01_run01, CAR, trial-mean Welch power, 1-Hz bins).
Outputs: results/fooof_params.npz, results/fooof_correlations.csv, results/fooof_regressions.txt, figures/fooof_*.png"""
import os, warnings, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
import statsmodels.api as sm
import mne
from fooof import FOOOF
warnings.filterwarnings('ignore')

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
z = np.load(f'{ROOT}/results/subject_spectra_sess01run01.npz')
spec, slopes, freqs, lab = z['spec'], z['slope'], z['freqs'].astype(float), [str(l) for l in z['labels']]
FR = [2, 40]; fm_sel = (freqs >= FR[0]) & (freqs <= FR[1]); ff = freqs[fm_sel]
ns, nc = spec.shape[:2]
P = {k: np.full((ns, nc), np.nan) for k in ['offset', 'exponent', 'r2', 'alpha_pw', 'alpha_cf', 'periodic_alpha', 'ap_at10']}
flat = np.full((ns, nc, fm_sel.sum()), np.nan); apfit = np.full_like(flat, np.nan)
for i in range(ns):
    for c in range(nc):
        s = spec[i, c]
        if np.isnan(s).any(): continue
        fm = FOOOF(peak_width_limits=[2, 8], max_n_peaks=6, min_peak_height=0.05, aperiodic_mode='fixed', verbose=False)
        fm.fit(freqs, 10 ** s, FR)
        off, exp = fm.aperiodic_params_
        ap = off - exp * np.log10(fm.freqs)                  # aperiodic fit, log10 power
        P['offset'][i, c], P['exponent'][i, c], P['r2'][i, c] = off, exp, fm.r_squared_
        P['ap_at10'][i, c] = off - exp * np.log10(10)
        pk = fm.peak_params_; a = pk[(pk[:, 0] >= 7) & (pk[:, 0] <= 14)] if len(pk) else np.empty((0, 3))
        P['alpha_pw'][i, c] = a[:, 1].max() if len(a) else 0.0
        P['alpha_cf'][i, c] = a[a[:, 1].argmax(), 0] if len(a) else np.nan
        fl = fm.power_spectrum - ap                           # flattened (periodic) spectrum, log10 units
        P['periodic_alpha'][i, c] = fl[(fm.freqs >= 8) & (fm.freqs <= 12)].mean()
        flat[i, c], apfit[i, c] = fl, ap
np.savez(f'{ROOT}/results/fooof_params.npz', **P, flat=flat, apfit=apfit, freqs=ff, labels=np.array(lab), slope=slopes)
print('median fit R2 =', np.nanmedian(P['r2']).round(3), '| subjects x channels fitted:', np.isfinite(P['r2']).sum())

ROI = {'frontal': ['AF3', 'AF4', 'F3', 'F1', 'FZ', 'F2', 'F4'], 'F3': ['F3'], 'T7': ['T7'],
       'all channels': [l for l in lab if l not in ('CB1', 'CB2')]}
roi = lambda X, r: np.nanmean(X[:, [lab.index(c) for c in ROI[r]]], 1)
# observed alpha log power at the same channels (for reference: = aperiodic at alpha + periodic alpha)
obs_alpha = np.log10((10 ** spec[:, :, 8:13]).mean(-1))
PARAMS = {'observed 8-12 Hz log power': obs_alpha, 'aperiodic offset (flat shift)': P['offset'],
          'aperiodic exponent (1/f slope)': P['exponent'], 'aperiodic power at 10 Hz': P['ap_at10'],
          'periodic alpha (8-12 Hz above 1/f)': P['periodic_alpha'], 'alpha peak height (FOOOF PW)': P['alpha_pw'],
          'alpha peak frequency': P['alpha_cf']}
rng = np.random.default_rng(1)
rows = []
for rn in ROI:
    for pn, X in PARAMS.items():
        x = roi(X, rn); m = ~np.isnan(x); r, p = stats.pearsonr(x[m], slopes[m])
        bs = [stats.pearsonr(x[m][b], slopes[m][b])[0] for b in rng.integers(0, m.sum(), (2000, m.sum()))]
        rows.append(dict(roi=rn, param=pn, n=int(m.sum()), r=r, p=p, lo=np.percentile(bs, 2.5), hi=np.percentile(bs, 97.5)))
C = pd.DataFrame(rows); C.to_csv(f'{ROOT}/results/fooof_correlations.csv', index=False)
print(C.round(3).to_string(index=False))

zs = lambda v: (v - np.nanmean(v)) / np.nanstd(v)
out = []
for rn in ['frontal', 'all channels', 'T7']:
    D = pd.DataFrame({'slope': zs(slopes), 'offset': zs(roi(P['offset'], rn)), 'exponent': zs(roi(P['exponent'], rn)),
                      'periodic_alpha': zs(roi(P['periodic_alpha'], rn)), 'ap_at10': zs(roi(P['ap_at10'], rn))}).dropna()
    out.append(f'==== {rn} (n={len(D)}) ====')
    out.append('corr offset~exponent r = %.2f' % stats.pearsonr(D.offset, D.exponent)[0])
    for f in [['offset', 'exponent', 'periodic_alpha'], ['ap_at10', 'exponent', 'periodic_alpha'], ['ap_at10', 'periodic_alpha']]:
        m = sm.OLS(D.slope, sm.add_constant(D[f])).fit()
        out.append(f'slope ~ {" + ".join(f)}: R2={m.rsquared:.3f}; ' +
                   '; '.join(f'{k} b={m.params[k]:.2f} p={m.pvalues[k]:.3f}' for k in f))
open(f'{ROOT}/results/fooof_regressions.txt', 'w').write('\n'.join(out)); print('\n'.join(out))

# ------------------------- figure: decomposition summary (dark) -------------------------
plt.style.use('dark_background')
BLUE, RED, WHITE = '#4c9bff', '#ff4040', '#e6e6e6'
fig = plt.figure(figsize=(18, 11))
gs = fig.add_gridspec(2, 4, height_ratios=[1, 1], hspace=.35, wspace=.45)
q = np.quantile(slopes, [1 / 3, 2 / 3]); slow, fast = slopes <= q[0], slopes >= q[1]
ci = [lab.index(c) for c in ROI['frontal']]
# A: frontal spectra + aperiodic fits, fast vs slow tertile
ax = fig.add_subplot(gs[0, 0])
for g, col, nm in [(slow, BLUE, 'slow third'), (fast, RED, 'fast third')]:
    obs = np.nanmean(spec[g][:, ci][:, :, fm_sel], (0, 1)); apf = np.nanmean(apfit[g][:, ci], (0, 1))
    ax.plot(ff, obs, color=col, lw=2.2, label=f'{nm}: spectrum'); ax.plot(ff, apf, color=col, lw=1.4, ls='--', label=f'{nm}: 1/f fit')
ax.set_xscale('log'); ax.set_xticks([2, 5, 10, 20, 40]); ax.set_xticklabels([2, 5, 10, 20, 40])
ax.set(xlabel='Hz (log)', ylabel='log10 power', title='A. Frontal: spectrum and 1/f fit'); ax.legend(fontsize=8)
# B: flattened (periodic) spectra
ax = fig.add_subplot(gs[0, 1])
for g, col, nm in [(slow, BLUE, 'slow third'), (fast, RED, 'fast third')]:
    ax.plot(ff, np.nanmean(flat[g][:, ci], (0, 1)), color=col, lw=2.2, label=nm)
ax.axhline(0, color='0.5', lw=.8); ax.axvspan(8, 12, color='#262626', zorder=0)
ax.set(xlabel='Hz', ylabel='log10 power above 1/f', title='B. Frontal: periodic (above 1/f)'); ax.legend(fontsize=8)
# C: r(slope) by frequency, observed vs aperiodic vs periodic, mean over all channels
ax = fig.add_subplot(gs[0, 2])
allc = [lab.index(c) for c in ROI['all channels']]
def r_by_f(X):
    return np.array([np.nanmean([stats.pearsonr(X[~np.isnan(X[:, c, k]), c, k], slopes[~np.isnan(X[:, c, k])])[0] for c in allc])
                     for k in range(X.shape[2])])
ax.plot(ff, r_by_f(spec[:, :, fm_sel]), color=WHITE, lw=2.2, label='observed power')
ax.plot(ff, r_by_f(apfit), color='#ffb000', lw=2, label='aperiodic (1/f) fit')
ax.plot(ff, r_by_f(flat), color=RED, lw=2, label='periodic (above 1/f)')
ax.axhline(0, color='0.5', lw=.8); ax.axhline(.316, color='0.5', lw=.8, ls=':'); ax.axvspan(8, 12, color='#262626', zorder=0)
ax.set(xlabel='Hz', ylabel='r with learning slope (mean over channels)', title='C. Which component carries the correlation?')
ax.legend(fontsize=8)
# D: r with CI for each parameter, frontal and all-channel
ax = fig.add_subplot(gs[0, 3])
pl = list(PARAMS)[:6]
for j, (rn, col, dx) in enumerate([('frontal', RED, -.15), ('all channels', WHITE, .15)]):
    d = C[(C.roi == rn) & C.param.isin(pl)].set_index('param').loc[pl]
    y = np.arange(len(pl))[::-1] + dx
    ax.errorbar(d.r, y, xerr=[d.r - d.lo, d.hi - d.r], fmt='o', color=col, label=rn, capsize=2)
SHORT = ['observed alpha', '1/f offset', '1/f exponent', '1/f power @10 Hz', 'periodic alpha', 'alpha peak height']
ax.set_yticks(np.arange(len(pl))[::-1]); ax.set_yticklabels(SHORT, fontsize=9)
ax.axvline(0, color='0.5', lw=.8); ax.set(xlabel='r with learning slope (95% bootstrap CI)', title='D. Parameters vs learning')
ax.legend(fontsize=8, loc='lower right')
# E-H: topomaps of r for offset, exponent, periodic alpha, observed alpha
info = mne.create_info(lab, 1000, 'eeg')
info.set_montage(mne.channels.make_standard_montage('standard_1005'), match_case=False, on_missing='ignore')
keep = [i for i, l in enumerate(lab) if l not in ('CB1', 'CB2')]
info_k = mne.pick_info(info, keep)
for j, (pn, X) in enumerate([('observed 8-12 Hz log power', obs_alpha), ('aperiodic offset (flat shift)', P['offset']),
                             ('aperiodic exponent (1/f slope)', P['exponent']), ('periodic alpha (8-12 Hz above 1/f)', P['periodic_alpha'])]):
    ax = fig.add_subplot(gs[1, j])
    rr = np.array([stats.pearsonr(X[~np.isnan(X[:, c]), c], slopes[~np.isnan(X[:, c])])[0] for c in keep])
    im, _ = mne.viz.plot_topomap(rr, info_k, axes=ax, show=False, cmap='RdBu_r', vlim=(-.6, .6), contours=4)
    ax.set_title(f'{"EFGH"[j]}. {pn}\nr range {rr.min():.2f} to {rr.max():.2f}', fontsize=10)
cax = fig.add_axes([.93, .12, .01, .3]); fig.colorbar(im, cax=cax).set_label('r with learning slope')
fig.suptitle('Wang 2026: is the session-1 EEG -> learning-rate effect a flat shift, a 1/f slope change, or alpha-specific? '
             '(FOOOF 2-40 Hz, n = 39)', fontsize=14)
fig.savefig(f'{ROOT}/figures/fooof_decomposition.png', dpi=115, bbox_inches='tight'); plt.close(fig)
print('saved figures/fooof_decomposition.png')
