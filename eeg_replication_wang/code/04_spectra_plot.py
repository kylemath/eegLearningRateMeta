"""Per-subject session-1 spectra at every channel, coloured by learning slope (PI request, exploratory).
Uses the same source (sess01_run01, CAR) and the same Stieger rejection as the primary predictor in 02_analyze_wang.py.
Outputs: figures/spectra_by_channel_slope.png, figures/spectra_r_by_freq.png, results/subject_spectra_sess01run01.npz"""
import os, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
import mne
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FMAX = 45
robz = lambda x: (x - np.nanmedian(x)) / (1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x))))

T = pd.read_csv(f'{ROOT}/results/subject_table.csv').dropna(subset=['slope'])
spec, slopes, groups, subs = [], [], [], []
for _, r in T.iterrows():
    g, s = r.subject.split('_') if '_' in r.subject else (r.group, r.subject)
    z = np.load(f'{ROOT}/feats/{g}__{s}__{s}_sess01_run01.npz', allow_pickle=True)
    lab = [str(l).upper() for l in z['labels']]
    P = z['all_car'].astype(float); P = P[~np.isnan(P).any((1, 2))]
    bad = np.array([l in ('CB1', 'CB2') for l in lab])
    lb = np.log10(P[:, :, 1:41].mean(-1))
    bad |= robz(np.median(lb, 0)) > 3
    P = P[np.abs(robz(lb[:, ~bad].mean(1))) < 3]
    S = np.log10(P.mean(0)); S[bad] = np.nan            # channels x freqs (1-Hz bins, 0..45)
    spec.append(S); slopes.append(r.slope); groups.append(g); subs.append(r.subject)
spec, slopes = np.array(spec), np.array(slopes)
freqs = np.arange(spec.shape[2])
np.savez(f'{ROOT}/results/subject_spectra_sess01run01.npz', spec=spec, slope=slopes, freqs=freqs,
         labels=np.array(lab), subject=np.array(subs), group=np.array(groups))
print('subjects', len(slopes), 'spec', spec.shape)

# channel positions
info = mne.create_info([l for l in lab if l not in ('CB1', 'CB2')], 1000, 'eeg')
info.set_montage(mne.channels.make_standard_montage('standard_1005'), match_case=False, on_missing='ignore')
layout = mne.channels.make_eeg_layout(info, width=0.075, height=0.06)
pos = {n.upper(): p for n, p in zip(layout.names, layout.pos)}

fsel = (freqs >= 1) & (freqs <= FMAX)
norm = matplotlib.colors.Normalize(*np.percentile(slopes, [5, 95])); cmap = plt.cm.coolwarm
order = np.argsort(slopes)                                   # draw steepest learners last (on top)

# ---------- Figure 1: spectra per channel, lines coloured by slope ----------
fig = plt.figure(figsize=(22, 18))
ylo, yhi = np.nanpercentile(spec[:, :, fsel], [0.5, 99.5])
for ci, ch in enumerate(lab):
    if ch not in pos: continue
    x, y, w, h = pos[ch]
    ax = fig.add_axes([x * 0.92 + 0.02, y * 0.9 + 0.04, w * 0.95, h * 0.95])
    for i in order:
        ax.plot(freqs[fsel], spec[i, ci, fsel], color=cmap(norm(slopes[i])), lw=0.6, alpha=0.85)
    ax.axvspan(8, 12, color='0.85', zorder=0)
    ax.set_ylim(ylo, yhi); ax.set_xlim(1, FMAX)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(ch, fontsize=7, pad=1)
key = fig.add_axes([0.03, 0.06, 0.09, 0.08])
for i in order: key.plot(freqs[fsel], np.nanmean(spec[i][:, fsel], 0), color=cmap(norm(slopes[i])), lw=0.7)
key.axvspan(8, 12, color='0.85', zorder=0); key.set_xlim(1, FMAX)
key.set_title('mean of all channels', fontsize=8); key.set_xlabel('Hz', fontsize=8); key.set_ylabel('log10 power', fontsize=8)
key.tick_params(labelsize=7)
cax = fig.add_axes([0.93, 0.3, 0.012, 0.4])
fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax).set_label('learning slope (PVC pp/run)')
fig.suptitle(f'Wang 2026: session-1 spectra (sess01 run01, CAR, absolute log10 power) per subject, coloured by learning slope '
             f'(n={len(slopes)}; grey band = 8-12 Hz; panels share y-axis; 1-{FMAX} Hz)', fontsize=13)
fig.savefig(f'{ROOT}/figures/spectra_by_channel_slope.png', dpi=110); plt.close(fig)

# ---------- Figure 2: r(log power, slope) by frequency at each channel + channel x freq heatmap ----------
R = np.full(spec.shape[1:], np.nan)
for ci in range(spec.shape[1]):
    for fi in range(spec.shape[2]):
        v = spec[:, ci, fi]; m = ~np.isnan(v)
        if m.sum() > 10: R[ci, fi] = stats.pearsonr(v[m], slopes[m])[0]
fig = plt.figure(figsize=(22, 18))
for ci, ch in enumerate(lab):
    if ch not in pos: continue
    x, y, w, h = pos[ch]
    ax = fig.add_axes([x * 0.92 + 0.02, y * 0.9 + 0.04, w * 0.95, h * 0.95])
    ax.axvspan(8, 12, color='0.85', zorder=0); ax.axhline(0, color='k', lw=.5)
    ax.axhline(.316, color='C3', lw=.5, ls=':')              # |r| for p = .05 at n = 39
    ax.plot(freqs[fsel], R[ci, fsel], color='C0', lw=1.2)
    ax.set_ylim(-.4, .75); ax.set_xlim(1, FMAX); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(ch, fontsize=7, pad=1)
fig.suptitle('Wang 2026: correlation of session-1 log power with learning slope, by frequency (1-45 Hz) at each channel\n'
             'y from -0.4 to 0.75; red dotted = r .32 (p = .05 uncorrected, n = 39); grey band = 8-12 Hz', fontsize=13)
fig.savefig(f'{ROOT}/figures/spectra_r_by_freq.png', dpi=110); plt.close(fig)

# heatmap ordered front-to-back
keep = [ci for ci, ch in enumerate(lab) if ch in pos]
keep = sorted(keep, key=lambda ci: -pos[lab[ci]][1])
fig, ax = plt.subplots(figsize=(10, 12))
im = ax.imshow(R[keep][:, fsel], aspect='auto', cmap='RdBu_r', vmin=-.6, vmax=.6,
               extent=[1 - .5, FMAX + .5, len(keep) - .5, -.5])
ax.set_yticks(range(len(keep))); ax.set_yticklabels([lab[c] for c in keep], fontsize=6)
ax.set_xlabel('Hz'); ax.set_title('r(log power, learning slope): channels (front to back) x frequency')
for f in (8, 12): ax.axvline(f, color='k', lw=.6, ls='--')
fig.colorbar(im, ax=ax, label='Pearson r'); fig.tight_layout()
fig.savefig(f'{ROOT}/figures/spectra_r_heatmap.png', dpi=120); plt.close(fig)
pk = np.unravel_index(np.nanargmax(R[:, fsel]), R[:, fsel].shape)
print('peak r', np.nanmax(R[:, fsel]).round(3), 'at', lab[pk[0]], freqs[fsel][pk[1]], 'Hz')
print('mean r over channels by freq:', dict(zip(freqs[fsel], np.nanmean(R[:, fsel], 0).round(2))))
