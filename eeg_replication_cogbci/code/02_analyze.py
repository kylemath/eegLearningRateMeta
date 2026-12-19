"""Analysis per PREREG.md. Run after 01_extract.py (EEG features) and 01b_behav.py (MATB run metrics).
Outputs: results/*.csv|json, figures/*.png"""
import os, json, numpy as np, pandas as pd, warnings
from scipy import stats
import statsmodels.api as sm
import statsmodels.formula.api as smf
warnings.filterwarnings('ignore')
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(f"{ROOT}/results", exist_ok=True); os.makedirs(f"{ROOT}/figures", exist_ok=True)
rng = np.random.default_rng(2012)
ROI = {'frontal': ['AF3', 'AF4', 'F3', 'F1', 'Fz', 'F2', 'F4'],
       'posterior': ['O1', 'Oz', 'O2', 'PO3', 'POz', 'PO4'],
       'mu': ['C3', 'Cz', 'C4'], 'Fz': ['Fz']}
BANDS = {'alpha': (8, 12), 'alpha713': (7, 13), 'delta': (1, 4)}
LEVELS = ['Easy', 'Med', 'Diff']

# ======================= 1. behaviour: components, composites =======================
R = pd.read_csv(f"{ROOT}/results/matb_runs_raw.csv")
NB = pd.read_csv(f"{ROOT}/results/notebook.csv")
R = R.merge(NB[['subject', 'session', 'days_from_s1']], on=['subject', 'session'], how='left')
R['pos'] = [NB.set_index(['subject', 'session']).loc[(s, k), f'pos_MATB_{lv}'] for s, k, lv in zip(R.subject, R.session, R.level)]
R['n_prev_matb'] = R.groupby(['subject', 'session']).pos.rank(method='first') - 1
# signed so that higher = better
COMP = {'track': ('track_dist', -1), 'sys_acc': ('sysmon_acc', +1), 'sys_rt': ('sysmon_rt', -1),
        'resman': ('resman_dev', -1), 'comm_acc': ('comm_acc', +1)}
for c, (col, sgn) in COMP.items():
    R[c] = sgn * R[col]
    R[c + '_z'] = R.groupby('level')[c].transform(lambda x: (x - x.mean()) / x.std())
ZC = [c + '_z' for c in COMP]
R['comp'] = R[ZC].mean(axis=1, skipna=True)

# order-adjusted (sensitivity): residualise each component (within level) on serial position + #MATB runs done, subject FE
for c in COMP:
    R[c + '_za'] = np.nan
    for lv, g in R.groupby('level'):
        g = g.dropna(subset=[c + '_z'])
        if len(g) < 20: continue
        f = smf.ols(f'{c}_z ~ pos + n_prev_matb + C(subject)', data=g).fit()
        adj = g[c + '_z'] - f.params['pos'] * (g.pos - g.pos.mean()) - f.params['n_prev_matb'] * (g.n_prev_matb - g.n_prev_matb.mean())
        R.loc[g.index, c + '_za'] = adj
R['comp_adj'] = R[[c + '_za' for c in COMP]].mean(axis=1, skipna=True)
R.to_csv(f"{ROOT}/results/matb_runs_scored.csv", index=False)

W = R.pivot_table(index=['subject', 'session'], columns='level', values='comp')
WA = R.pivot_table(index=['subject', 'session'], columns='level', values='comp_adj')
SES = pd.DataFrame(index=W.index)
SES['primary'] = W[['Med', 'Diff']].mean(axis=1, skipna=False)
SES['all_levels'] = W[LEVELS].mean(axis=1, skipna=False)
for lv in LEVELS: SES[f'lvl_{lv}'] = W[lv]
SES['primary_orderadj'] = WA[['Med', 'Diff']].mean(axis=1, skipna=False)
for c in COMP:   # components separately (mean of z over Med+Diff where the component exists)
    SES[f'cmp_{c}'] = R[R.level.isin(['Med', 'Diff'])].groupby(['subject', 'session'])[c + '_z'].mean()
SES = SES.reset_index().merge(NB[['subject', 'session', 'days_from_s1', 'pos_MATB_Med', 'pos_MATB_Diff']], on=['subject', 'session'])
SES.to_csv(f"{ROOT}/results/session_scores.csv", index=False)


def slopes(col, x='session'):
    out = {}
    for s, g in SES.groupby('subject'):
        g = g.sort_values('session').dropna(subset=[col])
        if len(g) < 3: continue
        y = g[col].values; xx = g[x].values.astype(float)
        out[s] = dict(slope=np.polyfit(xx, y, 1)[0], logslope=np.polyfit(np.log(g.session.values), y, 1)[0],
                      diff=y[-1] - y[0], gain=y[1:].mean() - y[0], base=y[0], mean_perf=y.mean(), n_units=len(y))
    return pd.DataFrame(out).T


# ======================= 2. EEG predictors =======================
def robz(x):
    m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)) + 1e-12
    return (x - m) / s


ALL_LAB = None


def eeg(sub, ses, rec, ref='car', split=None, keep_bad=False):
    """Return dict band -> per-channel log10 power on ALL_LAB (NaN for missing/bad), plus QC."""
    global ALL_LAB
    f = f"{ROOT}/feats/sub-{sub:02d}_ses-S{ses}_{rec}.npz"
    if not os.path.exists(f): return None
    z = np.load(f, allow_pickle=True)
    lab = [str(l) for l in z['labels']]
    P = z[f'psd_{ref}'].astype(float)                 # epochs x ch x 41
    bad = z['bad'].astype(bool)
    if keep_bad: bad = np.zeros_like(bad)   # sensitivity: no channel exclusion from ROI (CAR unchanged)
    lb = np.log10(P[:, :, 1:41].mean(-1))
    keep = np.abs(robz(lb[:, ~bad].mean(1))) <= 3
    P = P[keep]
    if split is not None: P = P[split::2]
    out = {'n_epochs': int(keep.sum()), 'n_bad': int(bad.sum())}
    for b, (lo, hi) in BANDS.items():
        ch = np.log10(P.mean(0)[:, lo:hi + 1].mean(-1)); ch[bad] = np.nan
        out[b] = np.array([ch[lab.index(c)] if c in lab else np.nan for c in ALL_LAB])
    # exploratory relative alpha: log10(8-12 Hz mean / 1-40 Hz mean)
    ch = np.log10(P.mean(0)[:, 8:13].mean(-1) / P.mean(0)[:, 1:41].mean(-1)); ch[bad] = np.nan
    out['relalpha'] = np.array([ch[lab.index(c)] if c in lab else np.nan for c in ALL_LAB])
    return out


def roi(v, name):
    return np.nanmean([v[ALL_LAB.index(c)] for c in ROI[name]])


def predictors(rec, ses=1, ref='car', subs=range(1, 30), split=None, avg_recs=None, keep_bad=False):
    rows = {}
    for s in subs:
        recs = avg_recs or [rec]
        E = [eeg(s, ses, r, ref, split, keep_bad) for r in recs]
        if any(e is None for e in E): continue
        d = {'n_epochs': sum(e['n_epochs'] for e in E), 'n_bad': np.mean([e['n_bad'] for e in E])}
        for b in list(BANDS) + ['relalpha']:
            ch = np.nanmean([e[b] for e in E], axis=0)
            d[f'ch_{b}'] = ch
            for rn in ROI: d[f'{rn}_{b}'] = roi(ch, rn)
        rows[s] = d
    return rows


import glob
for _f in sorted(glob.glob(f"{ROOT}/feats/sub-*_ses-S1_RS_Beg_EC.npz"))[::-1]:
    ALL_LAB = [str(l) for l in np.load(_f, allow_pickle=True)['labels']]
    if 'Cz' in ALL_LAB: break


def corr_row(x, y, label, nboot=5000):
    x, y = np.asarray(x, float), np.asarray(y, float); m = ~(np.isnan(x) | np.isnan(y)); x, y = x[m], y[m]
    r, p = stats.pearsonr(x, y); rs, ps = stats.spearmanr(x, y)
    idx = rng.integers(0, len(x), (nboot, len(x)))
    bs = np.array([np.corrcoef(x[i], y[i])[0, 1] for i in idx])
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return dict(analysis=label, n=len(x), r=r, p=p, ci_lo=lo, ci_hi=hi, rho=rs, p_rho=ps)


def ols(df, y, xs):
    X = sm.add_constant((df[xs] - df[xs].mean()) / df[xs].std()); Y = (df[y] - df[y].mean()) / df[y].std()
    return sm.OLS(Y, X, missing='drop').fit()


if __name__ == '__main__':
    pd.set_option('display.width', 250, 'display.max_colwidth', 100)
    O = slopes('primary')
    PR = predictors('RS_Beg_EC')
    subs = [s for s in O.index if s in PR and PR[s]['n_epochs'] >= 15]
    print('subjects with slope:', len(O), ' with EC predictor:', len(PR), ' included:', len(subs))
    D = O.loc[subs].astype(float).copy()
    for k in ['n_epochs', 'n_bad', 'frontal_relalpha'] + [f'{rn}_{b}' for rn in ROI for b in BANDS]:
        D[k] = [PR[s][k] for s in subs]
    pos = SES.groupby('subject')[['pos_MATB_Med', 'pos_MATB_Diff']].mean().mean(axis=1)
    D['order_pos'] = pos.loc[subs].values
    p1 = SES[SES.session == 1].set_index('subject'); p3 = SES[SES.session == 3].set_index('subject')
    D['order_pos_change'] = (p3[['pos_MATB_Med', 'pos_MATB_Diff']].mean(1) - p1[['pos_MATB_Med', 'pos_MATB_Diff']].mean(1)).loc[subs].values
    D['no_cz'] = (np.array(subs) <= 9).astype(float)
    out = []
    prim = corr_row(D['frontal_alpha'], D['slope'], 'PRIMARY frontal alpha (S1 RS_Beg_EC, CAR, 8-12) vs MATB composite slope (Med+Diff), sessions 1-3', 10000)
    out.append(prim)
    print('PRIMARY', {k: (round(v, 4) if isinstance(v, float) else v) for k, v in prim.items()})
    # ---- exploratory: bands / ROIs (EC)
    for rn in ROI:
        for b in BANDS:
            if rn == 'frontal' and b == 'alpha': continue
            out.append(corr_row(D[f'{rn}_{b}'], D['slope'], f'EXPL EC {rn} {b} vs slope'))
    out.append(corr_row(D['frontal_relalpha'], D['slope'], 'EXPL EC frontal RELATIVE alpha (8-12/1-40 Hz) vs slope'))
    # ---- exploratory: alternative EEG sources
    alt = {'EO rest (RS_Beg_EO)': dict(rec='RS_Beg_EO'),
           'EC rest raw reference': dict(rec='RS_Beg_EC', ref='raw'),
           'EC rest, no bad-channel exclusion': dict(rec='RS_Beg_EC', keep_bad=True),
           'EO rest, no bad-channel exclusion': dict(rec='RS_Beg_EO', keep_bad=True),
           'MATB task Med+Diff': dict(rec=None, avg_recs=['MATBmed', 'MATBdiff']),
           'MATB task Easy': dict(rec='MATBeasy'), 'MATB task Med': dict(rec='MATBmed'), 'MATB task Diff': dict(rec='MATBdiff'),
           'MATB task all levels': dict(rec=None, avg_recs=['MATBeasy', 'MATBmed', 'MATBdiff'])}
    ALT = {}
    for nm, kw in alt.items():
        P2 = predictors(**kw); ALT[nm] = P2
        ss = [s for s in subs if s in P2]
        fa = [P2[s]['frontal_alpha'] for s in ss]; y = D.loc[ss, 'slope']
        out.append(corr_row(fa, y, f'EXPL frontal alpha, source={nm} vs slope'))
        out.append(corr_row([P2[s]['frontal_delta'] for s in ss], y, f'EXPL frontal delta, source={nm} vs slope'))
        out.append(corr_row([P2[s]['posterior_alpha'] for s in ss], y, f'EXPL posterior alpha, source={nm} vs slope'))
    for s in subs:
        for nm, key in (('EO rest (RS_Beg_EO)', 'eo'), ('MATB task Med+Diff', 'task')):
            if s in ALT[nm]: D.loc[s, f'frontal_alpha_{key}'] = ALT[nm][s]['frontal_alpha']
    # ---- exploratory: alternative outcomes
    for oc in ('logslope', 'diff', 'gain'):
        out.append(corr_row(D['frontal_alpha'], D[oc], f'EXPL frontal alpha vs {oc} (primary composite)'))
    alt_out = {'all_levels': 'all-levels composite', 'lvl_Easy': 'Easy composite', 'lvl_Med': 'Med composite',
               'lvl_Diff': 'Diff composite', 'primary_orderadj': 'order-adjusted composite (Med+Diff)'}
    alt_out.update({f'cmp_{c}': f'component {c} (Med+Diff z)' for c in COMP})
    OUTS = {}
    for col, nm in alt_out.items():
        Oa = slopes(col); OUTS[col] = Oa; ss = [s for s in subs if s in Oa.index]
        out.append(corr_row(D.loc[ss, 'frontal_alpha'], Oa.loc[ss, 'slope'], f'EXPL frontal alpha vs slope of {nm}'))
        if col in ('all_levels', 'primary_orderadj') or col.startswith('cmp_'):
            for nm2, key in (('EO', 'frontal_alpha_eo'), ('task Med+Diff', 'frontal_alpha_task')):
                out.append(corr_row(D.loc[ss, key], Oa.loc[ss, 'slope'], f'EXPL frontal alpha ({nm2}) vs slope of {nm}'))
    Od = slopes('primary', x='days_from_s1')
    out.append(corr_row(D['frontal_alpha'], Od.loc[subs, 'slope'], 'SENS frontal alpha vs composite slope on days since S1'))
    ss = [s for s in subs if s != 29]
    out.append(corr_row(D.loc[ss, 'frontal_alpha'], D.loc[ss, 'slope'], 'SENS primary excluding sub-29 (S3 at 193 d)'))
    # ---- baseline relations
    out.append(corr_row(D['base'], D['slope'], 'baseline composite (S1) vs slope'))
    out.append(corr_row(D['frontal_alpha'], D['base'], 'frontal alpha vs baseline composite (S1)'))
    out.append(corr_row(D['frontal_alpha'], D['mean_perf'], 'frontal alpha vs mean composite (S1-3)'))
    Rt = pd.DataFrame(out); Rt.to_csv(f"{ROOT}/results/correlations.csv", index=False)
    print(Rt.round(3).to_string())

    # ---- regressions
    reg = {}
    for name, xs in (('alpha', ['frontal_alpha']), ('alpha+base', ['frontal_alpha', 'base']),
                     ('alpha+base+order+montage', ['frontal_alpha', 'base', 'order_pos', 'order_pos_change', 'no_cz']),
                     ('delta+base', ['frontal_delta', 'base']), ('EO alpha+base', ['frontal_alpha_eo', 'base']),
                     ('task alpha+base', ['frontal_alpha_task', 'base'])):
        dd = D.dropna(subset=xs + ['slope']).astype(float); f = ols(dd, 'slope', xs)
        reg[name] = dict(n=int(f.nobs), r2=f.rsquared, beta=f.params.round(3).to_dict(), p=f.pvalues.round(4).to_dict(),
                         ci=dict(zip(f.params.index, f.conf_int().round(3).values.tolist())))
        print(name, reg[name])
    json.dump(reg, open(f"{ROOT}/results/regressions.json", 'w'), indent=1, default=float)

    # ---- channel map (EC, CAR): alpha & delta; BH-FDR + max-|r| permutation
    CM = {}
    for b in ('alpha', 'delta'):
        A = np.array([PR[s][f'ch_{b}'] for s in subs]); y = D['slope'].values
        nch = A.shape[1]; rr, pp = np.full(nch, np.nan), np.full(nch, np.nan)
        for c in range(nch):
            m = ~np.isnan(A[:, c])
            if m.sum() > 10: rr[c], pp[c] = stats.pearsonr(A[m, c], y[m])
        v = ~np.isnan(pp); q = np.full(nch, np.nan); order = np.argsort(pp[v]); pv = pp[v][order]
        qv = np.minimum.accumulate((pv * v.sum() / (np.arange(len(pv)) + 1))[::-1])[::-1]; tmp = np.empty(len(pv)); tmp[order] = np.minimum(qv, 1); q[v] = tmp
        Af = np.where(np.isnan(A), np.nanmean(A, 0), A); Z = (Af - Af.mean(0)) / Af.std(0)
        mx = np.array([np.max(np.abs(np.nan_to_num((Z * ((yp - yp.mean()) / yp.std())[:, None]).mean(0))))
                       for yp in (rng.permutation(y) for _ in range(5000))])
        pmax = [np.mean(mx >= abs(r)) if not np.isnan(r) else np.nan for r in rr]
        CM[b] = pd.DataFrame(dict(ch=ALL_LAB, r=rr, p=pp, q_fdr=q, p_maxperm=pmax, n=(~np.isnan(A)).sum(0)))
        CM[b].to_csv(f"{ROOT}/results/chanmap_{b}.csv", index=False)
        print(b, 'max|r|', np.nanmax(np.abs(rr)).round(3), 'min q', np.nanmin(q).round(3), 'min p_maxperm', np.nanmin(pmax))

    # ---- subject table (COMMON_SPEC columns)
    ST = pd.DataFrame({'dataset': 'COG-BCI (Hinss 2023, Zenodo 7413650 v4)', 'subject': [f'sub-{s:02d}' for s in subs],
                       'n_units': D['n_units'].astype(int).values, 'unit_type': 'session', 'slope': D['slope'].values,
                       'slope_z': ((D['slope'] - D['slope'].mean()) / D['slope'].std()).values,
                       'baseline_perf': D['base'].values, 'mean_perf': D['mean_perf'].values,
                       'frontal_alpha': D['frontal_alpha'].values, 'frontal_alpha713': D['frontal_alpha713'].values,
                       'frontal_delta': D['frontal_delta'].values, 'posterior_alpha': D['posterior_alpha'].values,
                       'mu_alpha': D['mu_alpha'].values, 'eeg_source': 'rest', 'group': 'none',
                       'notes': ['eyes-closed pre-task rest S1; Cz missing (mu=C3,C4)' if s <= 9 else 'eyes-closed pre-task rest S1' for s in subs]})
    for k in ('frontal_alpha_eo', 'frontal_alpha_task', 'logslope', 'diff', 'gain', 'n_epochs', 'order_pos'):
        ST[k] = D[k].values
    for col in ('all_levels', 'primary_orderadj', 'cmp_track', 'cmp_sys_acc', 'cmp_sys_rt', 'cmp_resman', 'cmp_comm_acc'):
        ST[f'slope_{col}'] = OUTS[col].reindex(subs)['slope'].values
    for k in (1, 2, 3):
        ST[f'composite_S{k}'] = SES[SES.session == k].set_index('subject').reindex(subs)['primary'].values
    ST.to_csv(f"{ROOT}/results/subject_table.csv", index=False)
    D.to_csv(f"{ROOT}/results/subject_table_full.csv")

    # ======================= figures =======================
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, mne
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.3))
    ax[0].scatter(D.frontal_alpha, D.slope, c='k')
    for s in subs: ax[0].annotate(str(s), (D.loc[s, 'frontal_alpha'], D.loc[s, 'slope']), fontsize=7, alpha=.6)
    b_, a_ = np.polyfit(D.frontal_alpha, D.slope, 1); xx = np.linspace(D.frontal_alpha.min(), D.frontal_alpha.max(), 10); ax[0].plot(xx, a_ + b_ * xx, 'k-')
    ax[0].set(xlabel='S1 eyes-closed rest frontal log10 alpha (8-12 Hz, CAR)', ylabel='MATB composite slope (z/session)',
              title=f"PRIMARY r={prim['r']:.2f} [{prim['ci_lo']:.2f},{prim['ci_hi']:.2f}] p={prim['p']:.3f} n={prim['n']}")
    ss = D.dropna(subset=['frontal_alpha_task']).index
    ax[1].scatter(D.loc[ss, 'frontal_alpha_task'], D.loc[ss, 'slope'], c='C1')
    rr_ = stats.pearsonr(D.loc[ss, 'frontal_alpha_task'], D.loc[ss, 'slope'])
    ax[1].set(xlabel='S1 MATB (Med+Diff) task frontal log10 alpha', ylabel='slope', title=f'Exploratory: task EEG, r={rr_[0]:.2f}, p={rr_[1]:.3f}')
    ax[2].scatter(D.base, D.slope, c='C2'); rr_ = stats.pearsonr(D.base, D.slope)
    ax[2].set(xlabel='S1 composite (baseline)', ylabel='slope', title=f'Baseline vs slope, r={rr_[0]:.2f}')
    plt.tight_layout(); plt.savefig(f"{ROOT}/figures/primary_scatter.png", dpi=130); plt.close()
    # learning curves
    fig, ax = plt.subplots(1, 3, figsize=(15, 4))
    g = SES.groupby('session')
    for c in ['primary', 'all_levels', 'lvl_Easy', 'lvl_Med', 'lvl_Diff']:
        ax[0].errorbar(g[c].mean().index, g[c].mean(), g[c].sem(), label=c, capsize=3)
    ax[0].legend(fontsize=8); ax[0].set(xlabel='session', ylabel='composite (z)', title='Group MATB learning curves', xticks=[1, 2, 3])
    for c in COMP:
        ax[1].errorbar(g[f'cmp_{c}'].mean().index, g[f'cmp_{c}'].mean(), g[f'cmp_{c}'].sem(), label=c, capsize=3)
    ax[1].legend(fontsize=8); ax[1].set(xlabel='session', ylabel='component z (Med+Diff)', title='Components', xticks=[1, 2, 3])
    for s, gg in SES.groupby('subject'): ax[2].plot(gg.session, gg.primary, '-', alpha=.4)
    ax[2].set(xlabel='session', ylabel='primary composite', title='Individual curves', xticks=[1, 2, 3])
    plt.tight_layout(); plt.savefig(f"{ROOT}/figures/learning_curves.png", dpi=130); plt.close()
    # topomaps
    try:
        mont = mne.channels.make_standard_montage('standard_1005'); pos = {k.upper(): v for k, v in mont.get_positions()['ch_pos'].items()}
        keep = [i for i, c in enumerate(ALL_LAB) if c.upper() in pos]
        info = mne.create_info([ALL_LAB[i] for i in keep], 500, 'eeg'); info.set_montage(mont, match_case=False)
        fig, ax = plt.subplots(1, 2, figsize=(9, 4.5))
        for a, b in zip(ax, ('alpha', 'delta')):
            r = np.nan_to_num(CM[b].r.values)[keep]
            im, _ = mne.viz.plot_topomap(r, info, axes=a, show=False, vlim=(-.6, .6), cmap='RdBu_r', sensors=True)
            a.set_title(f'{b}: r(S1 EC log power, slope)\nFDR q<.05 channels: {(CM[b].q_fdr < .05).sum()}', fontsize=10)
        fig.colorbar(im, ax=ax, shrink=.7, label='Pearson r'); plt.savefig(f"{ROOT}/figures/channel_map.png", dpi=130); plt.close()
    except Exception as e:
        print('topomap failed', e)
    # spectra sanity
    fig, ax = plt.subplots(figsize=(6, 4))
    for rec, nm in (('RS_Beg_EC', 'EC rest'), ('RS_Beg_EO', 'EO rest'), ('MATBdiff', 'MATB Diff')):
        S = []
        for s in subs:
            f = f"{ROOT}/feats/sub-{s:02d}_ses-S1_{rec}.npz"
            if not os.path.exists(f): continue
            z = np.load(f, allow_pickle=True); lab = [str(l) for l in z['labels']]
            S.append(np.log10(z['psd_car'].mean(0)[[lab.index(c) for c in ROI['frontal']]].mean(0)))
        ax.plot(np.arange(41), np.mean(S, 0), label=nm)
    ax.axvspan(8, 12, alpha=.15); ax.legend(); ax.set(xlabel='Hz', ylabel='log10 power (uV^2/Hz)', title='Session-1 frontal ROI spectra (mean)')
    plt.tight_layout(); plt.savefig(f"{ROOT}/figures/spectra.png", dpi=130); plt.close()
    print('slope mean/sd', D.slope.mean(), D.slope.std(), 'n', len(D))
