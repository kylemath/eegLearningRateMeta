"""Session-1 spectra at the main 10-20 sites, one line per subject coloured blue (slow) -> white (median) -> red (fast learner), on black.
Reads results/subject_spectra_sess01run01.npz written by 04_spectra_plot.py.
Outputs: figures/spectra_1020_slope.png, figures/spectra_1020_r_by_freq.png"""
import os, numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
plt.style.use('dark_background')
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
z = np.load(f'{ROOT}/results/subject_spectra_sess01run01.npz')
spec, slopes, freqs, lab = z['spec'], z['slope'], z['freqs'], [str(l) for l in z['labels']]
GRID = {'FP1': (0, 1), 'FP2': (0, 3),
        'F7': (1, 0), 'F3': (1, 1), 'FZ': (1, 2), 'F4': (1, 3), 'F8': (1, 4),
        'T7': (2, 0), 'C3': (2, 1), 'CZ': (2, 2), 'C4': (2, 3), 'T8': (2, 4),
        'P7': (3, 0), 'P3': (3, 1), 'PZ': (3, 2), 'P4': (3, 3), 'P8': (3, 4),
        'O1': (4, 1), 'OZ': (4, 2), 'O2': (4, 3)}
fsel = (freqs >= 1) & (freqs <= 40); f = freqs[fsel]
cmap = LinearSegmentedColormap.from_list('blue_white_red', ['#2c7bff', '#9ecbff', '#ffffff', '#ff9e9e', '#ff2a2a'])
lo, hi = np.percentile(slopes, [5, 95])
norm = TwoSlopeNorm(vcenter=np.median(slopes), vmin=lo, vmax=hi)   # white = median learner
order = np.argsort(np.abs(slopes - np.median(slopes)))       # extremes (blue and red) drawn on top of median (white)
nm = lambda c: c[0] + c[1:].lower() if c not in ('FP1', 'FP2') else 'Fp' + c[2]


def grid_fig():
    fig, axs = plt.subplots(5, 5, figsize=(17, 15), sharex=True)
    for a in axs.flat: a.set_visible(False)
    return fig, axs


# ---------- spectra ----------
fig, axs = grid_fig()
sub = spec[:, :, fsel]
ylo, yhi = np.nanpercentile(sub[:, [lab.index(c) for c in GRID]], [0.5, 99.5])
for ch, (r, c) in GRID.items():
    ax = axs[r, c]; ax.set_visible(True); ci = lab.index(ch)
    ax.axvspan(8, 12, color='#262626', zorder=0)
    for i in order:
        ax.plot(f, sub[i, ci], color=cmap(norm(slopes[i])), lw=1.1, alpha=0.95)
    a = np.log10((10 ** sub[:, ci, (f >= 8) & (f <= 12)]).mean(1))   # log of mean 8-12 Hz power, as in the primary
    ok = ~np.isnan(a); rr = stats.pearsonr(a[ok], slopes[ok])[0]
    ax.set_title(f'{nm(ch)}   alpha r = {rr:.2f}', fontsize=12)
    ax.set_ylim(ylo, yhi); ax.set_xlim(1, 40); ax.tick_params(labelsize=9)
    if c == 0 or (r, c) in [(0, 1), (4, 1)]: ax.set_ylabel('log10 power', fontsize=10)
    if r == 4 or (r, c) in [(3, 0), (3, 4)]: ax.set_xlabel('Hz', fontsize=10); ax.tick_params(labelbottom=True)
cax = fig.add_axes([0.42, 0.84, 0.16, 0.018])
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation='horizontal')
cb.set_label('learning slope (PVC % per run)\nwhite = median learner', fontsize=11)
fig.suptitle(f'Wang 2026: session-1 EEG spectra, one line per subject (n = {len(slopes)}), coloured by later learning rate\n'
             'absolute log10 power, average reference; shaded = 8-12 Hz; r = correlation of mean 8-12 Hz log power with slope',
             fontsize=14)
fig.tight_layout(rect=[0, 0, 1, 0.93])
fig.savefig(f'{ROOT}/figures/spectra_1020_slope.png', dpi=120); plt.close(fig)

# ---------- r(power, slope) by frequency ----------
fig, axs = grid_fig()
for ch, (r, c) in GRID.items():
    ax = axs[r, c]; ax.set_visible(True); ci = lab.index(ch)
    ok = ~np.isnan(sub[:, ci, 0])                              # subjects with this channel good
    R = [stats.pearsonr(sub[ok, ci, k], slopes[ok])[0] for k in range(sub.shape[2])]
    ax.axvspan(8, 12, color='#262626', zorder=0); ax.axhline(0, color='0.6', lw=.8)
    ax.axhline(.316, color='0.6', lw=.8, ls=':')
    ax.plot(f, R, color='#ff2a2a', lw=2)
    ax.set_ylim(-.3, .7); ax.set_xlim(1, 40); ax.set_title(nm(ch), fontsize=12); ax.tick_params(labelsize=9)
    if c == 0 or (r, c) in [(0, 1), (4, 1)]: ax.set_ylabel('r with slope', fontsize=10)
    if r == 4 or (r, c) in [(3, 0), (3, 4)]: ax.set_xlabel('Hz', fontsize=10); ax.tick_params(labelbottom=True)
fig.suptitle('Wang 2026: correlation of session-1 log power with later learning slope, by frequency (n = 39)\n'
             'dotted line = r .32 (p = .05, uncorrected); shaded = 8-12 Hz', fontsize=14)
fig.tight_layout(rect=[0, 0, 1, 0.94])
fig.savefig(f'{ROOT}/figures/spectra_1020_r_by_freq.png', dpi=120); plt.close(fig)
print('done')
