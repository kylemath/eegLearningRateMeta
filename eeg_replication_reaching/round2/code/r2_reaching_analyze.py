"""Round 2 (2012 protocol) analysis, per round2/PREREG2.md. Run after r2_reaching_extract.py.
Behaviour (lr_log = slope of -lnNARJ on ln(trial), trials 1-100; init_perf = mean trials 1-10) is taken from round 1
(results/behaviour_subject.csv, columns slope_log12 / baseline_perf), unchanged."""
import os, sys, json, warnings, numpy as np, pandas as pd
from scipy import stats
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__)); R2 = os.path.dirname(HERE); R1 = os.path.dirname(R2)
RES, FIG = f"{R2}/results", f"{R2}/figures"
rng = np.random.default_rng(2012)
FRONTAL = ['AF3', 'AF4', 'F3', 'F1', 'Fz', 'F2', 'F4']
EXCL = ['TP9', 'TP10']

O = pd.read_csv(f"{R1}/results/behaviour_subject.csv", index_col=0)
SUBS = sorted(O.index, key=lambda s: int(s[1:]))
Z = {s: np.load(f"{R2}/feats/{s}.npz", allow_pickle=True) for s in SUBS}
LAB = [str(l) for l in Z[SUBS[0]]['labels']]; F = Z[SUBS[0]]['f']
ALLCH = [i for i, l in enumerate(LAB) if l not in EXCL]


def band(P, lo, hi):          # ch x f -> per-channel log10 mean band power
    m = (F >= lo) & (F <= hi); return np.log10(P[..., m].mean(-1))


def rob(x): x = np.asarray(x, float); m = np.nanmedian(x); return (x - m) / (1.4826 * np.nanmedian(np.abs(x - m)))


def chvals(s, key, lo=7, hi=12):
    z = Z[s]; v = band(z[key].astype(float), lo, hi); v[z['bad']] = np.nan; v[[LAB.index(c) for c in EXCL]] = np.nan; return v


def tb_psd(s, ref):
    z = Z[s]; P = z[f'tb_{ref}'].astype(float); bad = z['bad']
    P = P[~np.isnan(P).any((1, 2))]
    lb = np.log10(P[:, ~bad][:, :, 2:91].mean(-1)).mean(1)
    return P[np.abs(rob(lb)) < 3].mean(0), int((np.abs(rob(lb)) < 3).sum())


def summ(v): return dict(all=np.nanmean(v[ALLCH]), F3=v[LAB.index('F3')], frontal=np.nanmean(v[[LAB.index(c) for c in FRONTAL]]))


D = pd.DataFrame(index=SUBS); D.index.name = 'subject'
D['lr_log'] = O.slope_log12; D['init_perf'] = O.baseline_perf
CH = {}
for s in SUBS:
    for src, key in (('mastoid', 'pre_lm'), ('car', 'pre_car'), ('post_mastoid', 'post_lm'), ('odd_mastoid', 'pre_lm_odd'), ('even_mastoid', 'pre_lm_even')):
        for lo, hi, bn in ((7, 12, 'alpha'), (8, 12, 'alpha812')):
            v = chvals(s, key, lo, hi)
            if src == 'mastoid' and bn == 'alpha': CH.setdefault('lm', []).append(v)
            if src == 'car' and bn == 'alpha': CH.setdefault('car', []).append(v)
            for k, x in summ(v).items(): D.loc[s, f'{bn}_{k}_{src}'] = x
    for ref in ('lm', 'car'):
        P, n = tb_psd(s, ref); v = band(P, 7, 12); v[Z[s]['bad']] = np.nan; v[[LAB.index(c) for c in EXCL]] = np.nan
        for k, x in summ(v).items(): D.loc[s, f'alpha_{k}_tb_{ref}'] = x
        D.loc[s, 'n_tb'] = n
    D.loc[s, 'reference_used'] = 'linked mastoids (%s+%s)/2; recorded ref TPP9h' % tuple(str(x) for x in Z[s]['ref_pair'])
    D.loc[s, 'nwin_pre'] = int(Z[s]['pre_nwin_ok'])
CH = {k: np.array(v) for k, v in CH.items()}


# ------------------------------------------------------------------ stats
def pcorr_vec(x, y, c):
    """partial r of x,y | c for arrays of shape (..., n)"""
    def res(a, c):
        a = a - a.mean(-1, keepdims=True); cc = c - c.mean(-1, keepdims=True)
        return a - (a * cc).sum(-1, keepdims=True) / (cc * cc).sum(-1, keepdims=True) * cc
    rx, ry = res(x, c), res(y, c)
    return (rx * ry).sum(-1) / np.sqrt((rx ** 2).sum(-1) * (ry ** 2).sum(-1))


def rvec(x, y):
    x = x - x.mean(-1, keepdims=True); y = y - y.mean(-1, keepdims=True)
    return (x * y).sum(-1) / np.sqrt((x ** 2).sum(-1) * (y ** 2).sum(-1))


IDX = rng.integers(0, len(SUBS), (10000, len(SUBS)))


def test(xcol, label, df=D, ycol='lr_log', ccol='init_perf'):
    d = df[[xcol, ycol, ccol]].dropna().astype(float); x, y, c = d[xcol].values, d[ycol].values, d[ccol].values; n = len(d)
    pr = pcorr_vec(x, y, c); t = pr * np.sqrt((n - 3) / (1 - pr ** 2)); pp = 2 * stats.t.sf(abs(t), n - 3)
    idx = IDX if n == len(SUBS) else rng.integers(0, n, (10000, n))
    bp = pcorr_vec(x[idx], y[idx], c[idx]); br = rvec(x[idx], y[idx])
    r, p = stats.pearsonr(x, y); rho, prho = stats.spearmanr(x, y)
    return dict(analysis=label, predictor=xcol, n=n, partial_r=pr, partial_p=pp, partial_lo=np.nanpercentile(bp, 2.5),
                partial_hi=np.nanpercentile(bp, 97.5), r=r, p=p, r_lo=np.nanpercentile(br, 2.5), r_hi=np.nanpercentile(br, 97.5), rho=rho, p_rho=prho)


rows = [test('alpha_all_mastoid', 'PRIMARY all-channel 7-12 Hz, linked mastoids, pre-rest')]
for col, lab in (('alpha_F3_mastoid', 'F3 7-12 linked mastoids pre-rest'), ('alpha_frontal_mastoid', 'frontal ROI 7-12 linked mastoids pre-rest'),
                 ('alpha_all_car', 'EXPL all-channel 7-12 CAR pre-rest'), ('alpha_F3_car', 'EXPL F3 7-12 CAR pre-rest'),
                 ('alpha_frontal_car', 'EXPL frontal 7-12 CAR pre-rest'),
                 ('alpha_all_tb_lm', 'block-1 trial-baseline all-ch 7-12 linked mastoids'), ('alpha_F3_tb_lm', 'block-1 trial-baseline F3 linked mastoids'),
                 ('alpha_frontal_tb_lm', 'block-1 trial-baseline frontal linked mastoids'),
                 ('alpha_all_tb_car', 'block-1 trial-baseline all-ch CAR'), ('alpha_frontal_tb_car', 'block-1 trial-baseline frontal CAR'),
                 ('alpha812_all_mastoid', 'ROBUST all-ch 8-12 linked mastoids'), ('alpha812_F3_mastoid', 'ROBUST F3 8-12 linked mastoids'),
                 ('alpha812_frontal_mastoid', 'ROBUST frontal 8-12 linked mastoids'),
                 ('alpha_all_post_mastoid', 'DESCRIPTIVE post-rest (after learning) all-ch linked mastoids'),
                 ('alpha_F3_post_mastoid', 'DESCRIPTIVE post-rest F3 linked mastoids')):
    rows.append(test(col, lab))
m = (np.abs(rob(D.alpha_all_mastoid)) < 3) & (np.abs(rob(D.lr_log)) < 3) & (np.abs(rob(D.init_perf)) < 3)
rows.append(test('alpha_all_mastoid', f'SENS primary, robust |z|<3 on predictor/lr/init (n={int(m.sum())})', df=D[m]))
rows.append(dict(analysis='init_perf vs lr_log', predictor='init_perf', n=len(D), r=stats.pearsonr(D.init_perf, D.lr_log)[0], p=stats.pearsonr(D.init_perf, D.lr_log)[1]))

# ------------------------------------------------------------------ FOOOF (exploratory)
from fooof import FOOOF
FR = [2, 40]
FP = {}
for ref, key in (('lm', 'pre_lm'), ('car', 'pre_car')):
    par = {k: np.full((len(SUBS), len(LAB)), np.nan) for k in ('offset', 'exponent', 'ap_at10', 'periodic_alpha', 'r2')}
    for i, s in enumerate(SUBS):
        z = Z[s]
        for c in range(len(LAB)):
            if z['bad'][c] or LAB[c] in EXCL: continue
            fm = FOOOF(peak_width_limits=[2, 8], max_n_peaks=6, min_peak_height=0.05, aperiodic_mode='fixed', verbose=False)
            fm.fit(F[1:], z[key][c, 1:].astype(float), FR)
            off, ex = fm.aperiodic_params_; ap = off - ex * np.log10(fm.freqs); fl = fm.power_spectrum - ap
            par['offset'][i, c], par['exponent'][i, c], par['r2'][i, c] = off, ex, fm.r_squared_
            par['ap_at10'][i, c] = off - ex; par['periodic_alpha'][i, c] = fl[(fm.freqs >= 8) & (fm.freqs <= 12)].mean()
    FP[ref] = par
    sfx = '' if ref == 'lm' else '_car'
    for k in ('offset', 'exponent', 'ap_at10', 'periodic_alpha'):
        nm = {'offset': 'ap_offset', 'exponent': 'ap_exponent', 'ap_at10': 'ap_at10', 'periodic_alpha': 'periodic_alpha'}[k]
        D[f'{nm}_all{sfx}'] = np.nanmean(par[k][:, ALLCH], 1); D[f'{nm}_F3{sfx}'] = par[k][:, LAB.index('F3')]
np.savez(f"{RES}/fooof_params_round2.npz", **{f'{r}_{k}': v for r, p in FP.items() for k, v in p.items()}, labels=np.array(LAB), subjects=np.array(SUBS))
for sfx, rl in (('', 'linked mastoids'), ('_car', 'CAR')):
    for k in ('ap_offset', 'ap_exponent', 'ap_at10', 'periodic_alpha'):
        for roi in ('all', 'F3'):
            rows.append(test(f'{k}_{roi}{sfx}', f'EXPL FOOOF {k} {roi} ({rl}, pre-rest)'))
R = pd.DataFrame(rows); R.to_csv(f"{RES}/correlations_round2.csv", index=False)
pd.set_option('display.width', 250, 'display.max_colwidth', 70)
print(R[['analysis', 'n', 'partial_r', 'partial_p', 'partial_lo', 'partial_hi', 'r', 'p', 'r_lo', 'r_hi', 'rho']].round(3).to_string())


# ------------------------------------------------------------------ channel maps (mastoid & CAR), BH-FDR + max-|r| permutation
def bh(p):
    p = np.asarray(p); q = np.full(len(p), np.nan); v = ~np.isnan(p); pv = p[v]; o = np.argsort(pv)
    qq = np.minimum.accumulate((pv[o] * len(pv) / (np.arange(len(pv)) + 1))[::-1])[::-1]
    t = np.empty(len(pv)); t[o] = np.minimum(qq, 1); q[v] = t; return q


y, c0 = D.lr_log.values, D.init_perf.values
MAP = {}
log = []
for ref in ('lm', 'car'):
    A = CH[ref]; nch = A.shape[1]
    rr, pp, pr_, ppr = (np.full(nch, np.nan) for _ in range(4))
    for c in range(nch):
        mm = ~np.isnan(A[:, c])
        if mm.sum() < 20: continue
        rr[c], pp[c] = stats.pearsonr(A[mm, c], y[mm])
        pr_[c] = pcorr_vec(A[mm, c], y[mm], c0[mm]); n = mm.sum()
        ppr[c] = 2 * stats.t.sf(abs(pr_[c] * np.sqrt((n - 3) / (1 - pr_[c] ** 2))), n - 3)
    Af = np.where(np.isnan(A), np.nanmean(A, 0), A); valid = ~np.isnan(rr)
    mx = np.array([np.nanmax(np.abs(rvec(Af[:, valid].T, rng.permutation(y)))) for _ in range(5000)])
    MAP[ref] = pd.DataFrame(dict(ch=LAB, r=rr, p=pp, q_fdr=bh(pp), p_maxperm=[np.mean(mx >= abs(v)) if not np.isnan(v) else np.nan for v in rr],
                                 partial_r=pr_, partial_p=ppr, partial_q_fdr=bh(ppr)))
    MAP[ref].to_csv(f"{RES}/chanmap_alpha712_{ref}.csv", index=False)
    M = MAP[ref]
    log.append(f'chanmap {ref}: r range {np.nanmin(rr):.3f}..{np.nanmax(rr):.3f} (max |r| at {LAB[int(np.nanargmax(np.abs(rr)))]}), '
               f'channels r>0: {(rr > 0).sum()}/{valid.sum()}, min p {np.nanmin(pp):.4f}, min q {np.nanmin(M.q_fdr):.3f}, min p_maxperm {np.nanmin(M.p_maxperm):.3f}; '
               f'partial r range {np.nanmin(pr_):.3f}..{np.nanmax(pr_):.3f}, min partial q {np.nanmin(M.partial_q_fdr):.3f}')

# ------------------------------------------------------------------ checks
sb = lambda r: 2 * r / (1 + r)
r = D[['alpha_all_odd_mastoid', 'alpha_all_even_mastoid']].corr().iloc[0, 1]; log.append(f'split-half (odd/even windows) all-ch LM alpha r={r:.3f}, SB={sb(r):.3f}')
for a, b in (('alpha_all_mastoid', 'alpha_all_car'), ('alpha_F3_mastoid', 'alpha_F3_car'), ('alpha_frontal_mastoid', 'alpha_frontal_car'),
             ('alpha_all_mastoid', 'alpha_F3_mastoid'), ('alpha_all_mastoid', 'alpha_all_tb_lm'), ('alpha_all_mastoid', 'alpha_all_post_mastoid'),
             ('alpha_all_mastoid', 'ap_offset_all'), ('alpha_all_mastoid', 'ap_at10_all'), ('alpha_all_mastoid', 'periodic_alpha_all'),
             ('ap_offset_all', 'ap_exponent_all')):
    log.append(f'corr({a}, {b}) = {D[[a, b]].corr().iloc[0, 1]:.3f}')
log.append(f'mean all-ch log10 7-12 power: LM {D.alpha_all_mastoid.mean():.3f}, CAR {D.alpha_all_car.mean():.3f}; F3: LM {D.alpha_F3_mastoid.mean():.3f}, CAR {D.alpha_F3_car.mean():.3f}')
d = D.alpha_all_post_mastoid - D.alpha_all_mastoid; log.append(f'post-pre all-ch LM alpha change {d.mean():+.3f}, Wilcoxon p={stats.wilcoxon(d).pvalue:.3g}')
log.append(f'FOOOF median R2: LM {np.nanmedian(FP["lm"]["r2"]):.3f}, CAR {np.nanmedian(FP["car"]["r2"]):.3f}')
log.append(f'reference pairs used: {D.reference_used.value_counts().to_dict()}')
log.append(f'block-1 trial-baseline trials kept: median {D.n_tb.median()}, min {D.n_tb.min()}; clean pre-rest windows median {D.nwin_pre.median()}, min {D.nwin_pre.min()}')
n = len(D)
for rho in (.39, .46, .3):
    pw = 1 - stats.norm.cdf(stats.norm.ppf(.975) - np.arctanh(rho) * np.sqrt(n - 4)); log.append(f'power to detect partial r={rho} at n={n}: {pw:.2f}')
print('\n'.join(log)); open(f"{RES}/checks_round2.txt", 'w').write('\n'.join(log) + '\n')
D.to_csv(f"{RES}/subject_table_round2_full.csv")
ST = pd.DataFrame(dict(dataset='EEG-VML (Ozdenizci et al. 2019; Zenodo 1434949)', subject=SUBS, lr_log=D.lr_log.values, init_perf=D.init_perf.values,
                       alpha_all_mastoid=D.alpha_all_mastoid.values, alpha_F3_mastoid=D.alpha_F3_mastoid.values,
                       alpha_frontal_mastoid=D.alpha_frontal_mastoid.values, alpha_all_car=D.alpha_all_car.values,
                       ap_offset_all=D.ap_offset_all.values, ap_exponent_all=D.ap_exponent_all.values, ap_at10_all=D.ap_at10_all.values,
                       periodic_alpha_all=D.periodic_alpha_all.values, reference_used=D.reference_used.values))
ST.to_csv(f"{RES}/subject_table_round2.csv", index=False)

# ------------------------------------------------------------------ figures
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, mne
P0 = R.iloc[0]
fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
ax[0].scatter(D.alpha_all_mastoid, D.lr_log); ax[0].set(xlabel='pre-rest log10 7-12 Hz, all channels, linked mastoids', ylabel='learning rate r (perf ~ ln trial, 1-100)',
                                                       title=f"simple r={P0.r:.2f} [{P0.r_lo:.2f},{P0.r_hi:.2f}] p={P0.p:.3f}")
res = lambda a, b: a - np.polyval(np.polyfit(b, a, 1), b)
ax[1].scatter(res(D.alpha_all_mastoid.values, c0), res(y, c0)); ax[1].set(xlabel='alpha | init_perf (residual)', ylabel='learning rate | init_perf (residual)',
                                                                          title=f"PRIMARY partial r={P0.partial_r:.2f} [{P0.partial_lo:.2f},{P0.partial_hi:.2f}] p={P0.partial_p:.3f}")
sel = R[R.analysis.str.contains('PRIMARY|^F3|frontal ROI|EXPL all-channel 7-12 CAR|EXPL F3 7-12 CAR|EXPL frontal 7-12 CAR|trial-baseline all-ch|trial-baseline F3|trial-baseline frontal linked', regex=True)]
yy = np.arange(len(sel))[::-1]
ax[2].errorbar(sel.partial_r, yy, xerr=[sel.partial_r - sel.partial_lo, sel.partial_hi - sel.partial_r], fmt='o', capsize=2)
ax[2].set_yticks(yy); ax[2].set_yticklabels([a.replace('EXPL ', '').replace('PRIMARY ', '*')[:42] for a in sel.analysis], fontsize=7)
ax[2].axvline(0, color='k', lw=.8); ax[2].axvline(.39, color='r', ls=':', lw=1, label='2012 partial r=.39'); ax[2].legend(fontsize=7)
ax[2].set(xlabel='partial r (| init_perf), 95% bootstrap CI', title='All alpha predictors')
plt.tight_layout(); plt.savefig(f"{FIG}/primary_round2.png", dpi=130); plt.close()
try:
    mont = mne.channels.make_standard_montage('standard_1005'); pos = {k.upper(): v for k, v in mont.get_positions()['ch_pos'].items()}
    nm = [l.split('/')[0].upper() for l in LAB]
    fig, ax = plt.subplots(1, 4, figsize=(17, 4.5))
    for j, (ref, col) in enumerate((('lm', 'r'), ('lm', 'partial_r'), ('car', 'r'), ('car', 'partial_r'))):
        M = MAP[ref]; keep = [i for i in range(len(LAB)) if nm[i] in pos and not np.isnan(M[col].values[i])]
        xy = np.array([pos[nm[i]][:2] for i in keep])
        im, _ = mne.viz.plot_topomap(M[col].values[keep], xy, axes=ax[j], show=False, vlim=(-.5, .5), cmap='RdBu_r', sensors=True)
        ax[j].set_title(f"{'linked mastoids' if ref == 'lm' else 'CAR'}: {col} (7-12 Hz)\nrange {np.nanmin(M[col]):.2f}..{np.nanmax(M[col]):.2f}", fontsize=9)
    fig.colorbar(im, ax=ax, shrink=.7, label='r with learning rate'); plt.savefig(f"{FIG}/chanmap_round2.png", dpi=130); plt.close()
except Exception as e:
    print('topomap failed', e)
# spectra: fast vs slow learners (tertiles), all-channel mean, LM vs CAR
q = np.quantile(y, [1 / 3, 2 / 3]); slow, fast = y <= q[0], y >= q[1]
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
for a, key, ttl in ((ax[0], 'pre_lm', 'linked mastoids'), (ax[1], 'pre_car', 'CAR')):
    S = np.array([np.log10(np.nanmean(np.where(Z[s]['bad'][ALLCH, None], np.nan, Z[s][key][ALLCH].astype(float)), 0)) for s in SUBS])
    for g, colr, nm_ in ((slow, 'tab:blue', 'slowest third'), (fast, 'tab:red', 'fastest third')):
        a.plot(F, S[g].mean(0), color=colr, label=nm_)
    a.axvspan(7, 12, alpha=.15); a.set(xlim=(1, 40), xlabel='Hz', ylabel='log10 power (uV^2/Hz)', title=f'pre-rest, mean of all channels, {ttl}'); a.legend()
plt.tight_layout(); plt.savefig(f"{FIG}/spectra_round2.png", dpi=130); plt.close()
print('done')
