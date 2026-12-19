"""Analysis per PREREG.md (KIM-2022 team). Run after 01_extract.py.
Outputs: results/*.csv|json (incl. subject_table.csv in COMMON_SPEC format), figures/*.png"""
import glob, json, os, re, numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
F = f"{ROOT}/feats"
os.makedirs(f"{ROOT}/results", exist_ok=True); os.makedirs(f"{ROOT}/figures", exist_ok=True)
rng = np.random.default_rng(2012)
ROI = {'frontal': ['AF3', 'AF4', 'F3', 'F1', 'FZ', 'F2', 'F4'],
       'posterior': ['O1', 'OZ', 'O2', 'PO3', 'POZ', 'PO4'],
       'mu': ['C3', 'CZ', 'C4']}
BANDS = {'alpha': (8, 12), 'alpha713': (7, 13), 'delta': (1, 4), 'delta13': (1, 3)}
MIN_VALID = 5
UNRELIABLE = {(6, 2)}  # README: S06 session 2 unreliable

# ---------------- group / interval ----------------
xl = pd.read_excel(f"{ROOT}/IntervalData.xlsx", header=None)
xl.columns = ['subj', 'group', 'interval_days']; xl = xl.iloc[1:].astype({'subj': int})
GROUP = dict(zip(xl.subj, xl.group)); INTERVAL = dict(zip(xl.subj, pd.to_numeric(xl.interval_days, errors='coerce')))

# ---------------- 1. behaviour: per-run PVC ----------------
rows = []
for f in sorted(glob.glob(f"{F}/S*_Session*.npz")):
    s, k = map(int, re.findall(r'S(\d+)_Session(\d)', f)[0])
    z = np.load(f, allow_pickle=True)
    res, pp, rn, tk = z['tab_result'], z['tab_prePostIntervention'], z['tab_runNumber'].astype(int), z['tab_taskParadigm']
    for part, p in enumerate(('pre', 'post')):
        for r in range(1, 7):
            m = (pp == p) & (rn == r)
            h, mi, inv = np.sum(res[m] == 'hit'), np.sum(res[m] == 'miss'), np.sum(res[m] == 'invalid')
            task = str(tk[m][0]) if m.any() else ('LR' if r <= 3 else 'UD')
            rows.append(dict(subj=s, sess=k, part=part + 1, run_in_part=r, run_in_sess=part * 6 + r,
                             run_global=(k - 1) * 12 + part * 6 + r, task=task, n_trials=int(m.sum()), hits=int(h), misses=int(mi),
                             invalid=int(inv), pvc=100 * h / (h + mi) if h + mi >= MIN_VALID else np.nan,
                             reliable=(s, k) not in UNRELIABLE))
beh = pd.DataFrame(rows)
beh.to_csv(f"{ROOT}/results/run_pvc.csv", index=False)


# ---------------- 2. predictors (Stieger rejection + band logic) ----------------
def robz(x): m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)); return (x - m) / s


def chan_feats(P, sel=None):
    """P: units(trials/epochs) x 62 x 41 power. Identical to Stieger 02_analyze.predictors (minus artifact flag/noisechan)."""
    ok = ~np.isnan(P).any((1, 2))
    if sel is not None: ok &= sel
    P = P[ok].astype(float)
    badch = np.zeros(P.shape[1], bool)
    lb = np.log10(P[:, :, 1:41].mean(-1))
    badch |= robz(np.median(lb, 0)) > 3
    unit_ok = np.abs(robz(lb[:, ~badch].mean(1))) < 3
    P = P[unit_ok]
    out = {'n_units': int(unit_ok.sum()), 'n_badch': int(badch.sum()), 'badch': badch}
    for b, (lo, hi) in BANDS.items():
        ch = np.log10(P.mean(0)[..., lo:hi + 1].mean(-1)); ch[badch] = np.nan; out[b] = ch
    out['P_ok'] = P
    return out


LAB = None
def roi(feat, b, r): return np.nanmean(feat[b][[LAB.index(c) for c in ROI[r]]])


PRED = {}
for f in sorted(glob.glob(f"{F}/S*_RestingState.npz")):
    s = int(re.findall(r'S(\d+)_', f)[0]); z = np.load(f, allow_pickle=True); LAB = [str(l) for l in z['labels']]
    d = PRED.setdefault(s, {})
    d['rest_car'] = chan_feats(z['rest_car']); d['rest_raw'] = chan_feats(z['rest_raw'])
for f in sorted(glob.glob(f"{F}/S*_Session1.npz")):
    s = int(re.findall(r'S(\d+)_', f)[0]); z = np.load(f, allow_pickle=True)
    d = PRED.setdefault(s, {}); pre = z['tab_prePostIntervention'] == 'pre'
    d['iti_car'] = chan_feats(z['iti_car']); d['iti_raw'] = chan_feats(z['iti_raw'])
    d['iti_car_part1'] = chan_feats(z['iti_car'], pre); d['tgt_car'] = chan_feats(z['tgt_car'])


# ---------------- 3. outcomes ----------------
def ols_slope(y, x, task=None):
    m = ~np.isnan(y)
    if m.sum() < 4: return np.nan
    X = [np.ones(m.sum()), x[m]]
    if task is not None and len(np.unique(task[m])) > 1: X.append((task[m] == 'UD').astype(float))
    return np.linalg.lstsq(np.column_stack(X), y[m], rcond=None)[0][1]


def outcomes():
    out = {}
    for s, g in beh.groupby('subj'):
        g = g[g.reliable].sort_values('run_global')
        sess = set(g.sess)
        y, x, t = g.pvc.values, g.run_global.values.astype(float), g.task.values
        d = dict(sessions=''.join(map(str, sorted(sess))), n_runs_valid=int(np.sum(~np.isnan(y))))
        d['slope'] = ols_slope(y, x, t)
        for tk in ('LR', 'UD'):
            m = t == tk; d[f'slope_{tk}'] = ols_slope(y[m], x[m])
        d['logslope'] = ols_slope(y, np.log(x - x.min() + 1), t)
        s1 = g[g.sess == 1]
        d['base'] = s1[s1.part == 1].pvc.mean() if len(s1) else np.nan
        for tk in ('LR', 'UD'): d[f'base_{tk}'] = s1[(s1.part == 1) & (s1.task == tk)].pvc.mean() if len(s1) else np.nan
        d['mean_perf'] = np.nanmean(y)
        d['slope_s1'] = ols_slope(s1.pvc.values, s1.run_in_sess.values.astype(float), s1.task.values) if len(s1) else np.nan
        for tk in ('LR', 'UD'):
            m = s1.task.values == tk
            d[f'slope_s1_{tk}'] = ols_slope(s1.pvc.values[m], s1.run_in_sess.values[m].astype(float)) if len(s1) else np.nan
        if sess == {1, 2}:
            m1, m2 = g[g.sess == 1].pvc.mean(), g[g.sess == 2].pvc.mean()
            d['gain_s2_s1'] = m2 - m1
            for tk in ('LR', 'UD'): d[f'gain_{tk}'] = g[(g.sess == 2) & (g.task == tk)].pvc.mean() - g[(g.sess == 1) & (g.task == tk)].pvc.mean()
            yy = g.pvc.values; d['last_first'] = np.nanmean(yy[-6:]) - np.nanmean(yy[:6])
            mm = ~np.isnan(yy)
            X = np.column_stack([np.ones(mm.sum()), g.run_in_sess.values[mm], (g.sess.values[mm] == 2), (t[mm] == 'UD')]).astype(float)
            b = np.linalg.lstsq(X, yy[mm], rcond=None)[0]; d['slope_within_sa'] = b[1]; d['sess_effect_sa'] = b[2]
        # single-session 12-run slope (sensitivity for S06/S15/S25/S31)
        if len(sess) == 1:
            d['slope_single'] = ols_slope(y, g.run_in_sess.values.astype(float), t)
        out[s] = d
    return pd.DataFrame(out).T


O = outcomes()
O.to_csv(f"{ROOT}/results/subject_outcomes.csv")

# ---------------- 4. subject table ----------------
subs = sorted(set(PRED) | set(O.index))
T = []
for s in subs:
    p = PRED.get(s, {}); o = O.loc[s] if s in O.index else pd.Series(dtype=object)
    r = dict(dataset='Kim2022', subject=f'S{s:02d}', group=GROUP.get(s, np.nan))
    for src, key in (('', 'rest_car'), ('_iti', 'iti_car')):
        if key in p:
            r[f'frontal_alpha{src}'] = roi(p[key], 'alpha', 'frontal'); r[f'frontal_alpha713{src}'] = roi(p[key], 'alpha713', 'frontal')
            r[f'posterior_alpha{src}'] = roi(p[key], 'alpha', 'posterior'); r[f'mu_alpha{src}'] = roi(p[key], 'alpha', 'mu')
            if src == '':
                r['frontal_delta'] = roi(p[key], 'delta', 'frontal'); r['frontal_delta13'] = roi(p[key], 'delta13', 'frontal')
            else:
                r['frontal_delta_iti'] = roi(p[key], 'delta13', 'frontal'); r['frontal_delta_iti_1to4'] = roi(p[key], 'delta', 'frontal')
            r[f'n_units_eeg{src or "_rest"}'] = p[key]['n_units']; r[f'n_badch{src or "_rest"}'] = p[key]['n_badch']
    if 'iti_car_part1' in p: r['frontal_alpha_iti_part1'] = roi(p['iti_car_part1'], 'alpha', 'frontal'); r['frontal_delta_iti_part1'] = roi(p['iti_car_part1'], 'delta13', 'frontal')
    if 'tgt_car' in p: r['frontal_alpha_tgt'] = roi(p['tgt_car'], 'alpha', 'frontal'); r['frontal_delta_tgt'] = roi(p['tgt_car'], 'delta13', 'frontal')
    if 'rest_raw' in p: r['frontal_alpha_rawref'] = roi(p['rest_raw'], 'alpha', 'frontal')
    if 'iti_raw' in p: r['frontal_alpha_iti_rawref'] = roi(p['iti_raw'], 'alpha', 'frontal')
    for k in ['sessions', 'n_runs_valid', 'slope', 'slope_LR', 'slope_UD', 'logslope', 'base', 'base_LR', 'base_UD', 'mean_perf', 'slope_s1',
              'slope_s1_LR', 'slope_s1_UD', 'gain_s2_s1', 'gain_LR', 'gain_UD', 'last_first', 'slope_within_sa', 'sess_effect_sa', 'slope_single']:
        r[k] = o.get(k, np.nan) if len(o) else np.nan
    r['interval_days'] = INTERVAL.get(s, np.nan)
    T.append(r)
T = pd.DataFrame(T)
num = [c for c in T.columns if c not in ('dataset', 'subject', 'group', 'sessions')]
T[num] = T[num].apply(pd.to_numeric, errors='coerce')
T['s1_meditation'] = T.group.map({'MM': 1, 'MC': 1, 'CM': 0})
T['primary_included'] = (T.sessions == '12') & T.frontal_alpha.notna() & (T.n_runs_valid >= 18)
notes = []
for _, r in T.iterrows():
    n = []
    if r.subject == 'S06': n.append('session 2 unreliable (README), excluded; session-1-only slope in sensitivity')
    if r.subject in ('S15', 'S25'): n.append('session 1 only')
    if r.subject == 'S31': n.append('session 2 only; no session-1 BCI/ITI')
    n.append('primary sample' if r.primary_included else 'not in primary')
    notes.append('; '.join(n))
T['notes'] = notes
T['n_units'] = np.where(T.primary_included, T.n_runs_valid, np.nan)
T['unit_type'] = 'run'; T['eeg_source'] = 'rest'
T['baseline_perf'] = T['base']
T['slope_z'] = np.where(T.primary_included, (T.slope - T.slope[T.primary_included].mean()) / T.slope[T.primary_included].std(), np.nan)
T['slope_primary'] = np.where(T.primary_included, T.slope, np.nan)
REQ = ['dataset', 'subject', 'n_units', 'unit_type', 'slope', 'slope_z', 'baseline_perf', 'mean_perf', 'frontal_alpha', 'frontal_alpha713',
       'frontal_delta', 'posterior_alpha', 'mu_alpha', 'eeg_source', 'group', 'notes']
EXTRA = ['frontal_alpha_iti', 'frontal_delta_iti', 'frontal_delta_iti_1to4', 'frontal_alpha713_iti', 'posterior_alpha_iti', 'mu_alpha_iti',
         'frontal_alpha_iti_part1', 'frontal_delta_iti_part1', 'frontal_alpha_tgt', 'frontal_delta_tgt', 'frontal_alpha_rawref', 'frontal_alpha_iti_rawref',
         'frontal_delta13', 'primary_included', 'sessions', 'n_runs_valid', 's1_meditation', 'interval_days', 'slope_LR', 'slope_UD', 'base_LR', 'base_UD',
         'slope_s1', 'slope_s1_LR', 'slope_s1_UD', 'gain_s2_s1', 'gain_LR', 'gain_UD', 'logslope', 'last_first', 'slope_within_sa', 'sess_effect_sa',
         'slope_single', 'n_units_eeg_rest', 'n_badch_rest', 'n_units_eeg_iti', 'n_badch_iti']
OUT = T[REQ + EXTRA].copy()
# COMMON_SPEC: slope column = primary slope (NaN when the subject is not in the primary sample)
OUT['slope'] = T.slope_primary; OUT['mean_perf'] = np.where(T.primary_included, T.mean_perf, np.nan)
OUT['slope_all_avail'] = T.slope
OUT.to_csv(f"{ROOT}/results/subject_table.csv", index=False)


# ---------------- stats helpers ----------------
def boot_ci(x, y, n=10000):
    idx = rng.integers(0, len(x), (n, len(x)))
    xs, ys = x[idx], y[idx]
    xs = xs - xs.mean(1, keepdims=True); ys = ys - ys.mean(1, keepdims=True)
    v = (xs * ys).sum(1) / np.sqrt((xs ** 2).sum(1) * (ys ** 2).sum(1))
    return np.nanpercentile(v, [2.5, 97.5])


def corr_row(x, y, label, nboot=10000):
    x, y = np.asarray(x, float), np.asarray(y, float); m = ~(np.isnan(x) | np.isnan(y)); x, y = x[m], y[m]
    r, p = stats.pearsonr(x, y); rs, ps = stats.spearmanr(x, y); ci = boot_ci(x, y, nboot)
    return dict(analysis=label, n=len(x), r=r, p=p, ci_lo=ci[0], ci_hi=ci[1], rho=rs, p_rho=ps)


def ols(df, y, xs, dummies=()):
    d = df.dropna(subset=list(xs) + [y] + list(dummies)).copy()
    X = (d[xs] - d[xs].mean()) / d[xs].std()
    for dm in dummies: X = X.join(pd.get_dummies(d[dm], prefix=dm, drop_first=True).astype(float))
    X = sm.add_constant(X); Y = (d[y] - d[y].mean()) / d[y].std()
    return sm.OLS(Y, X).fit()


if __name__ == '__main__':
    D = T[T.primary_included].copy()
    D['group'] = pd.Categorical(D.group, categories=['CM', 'MC', 'MM'])
    out = []
    prim = corr_row(D.frontal_alpha, D.slope, 'PRIMARY rest frontal alpha 8-12 (CAR) vs PVC slope over runs 1..24 (LR+UD, task-adjusted)')
    out.append(prim)
    out.append(corr_row(D.frontal_alpha_iti, D.slope, 'SECONDARY (pooling) ITI frontal alpha (Stieger def.) vs primary slope'))
    out.append(corr_row(D.frontal_delta_iti, D.slope, 'SECONDARY (pooling) ITI frontal delta 1-3 (Stieger def.) vs primary slope'))
    for tk in ('LR', 'UD'):
        out.append(corr_row(D.frontal_alpha, D[f'slope_{tk}'], f'per-task: rest frontal alpha vs slope {tk}'))
        out.append(corr_row(D.frontal_alpha_iti, D[f'slope_{tk}'], f'per-task: ITI frontal alpha vs slope {tk}'))
    for col, lab in (('frontal_delta', 'rest frontal delta 1-4'), ('posterior_alpha', 'rest posterior alpha'), ('mu_alpha', 'rest central mu (C3,CZ,C4) 8-12'),
                     ('frontal_alpha713', 'rest frontal alpha 7-13'), ('frontal_delta_iti_1to4', 'ITI frontal delta 1-4'),
                     ('posterior_alpha_iti', 'ITI posterior alpha'), ('mu_alpha_iti', 'ITI mu'), ('frontal_alpha713_iti', 'ITI frontal alpha 7-13'),
                     ('frontal_alpha_iti_part1', 'ITI frontal alpha, part-1 (pre-intervention) trials only'), ('frontal_alpha_tgt', 'target-window frontal alpha'),
                     ('frontal_delta_tgt', 'target-window frontal delta 1-3'), ('frontal_alpha_rawref', 'rest frontal alpha, raw reference'),
                     ('frontal_alpha_iti_rawref', 'ITI frontal alpha, raw reference')):
        out.append(corr_row(D[col], D.slope, f'EXPL {lab} vs primary slope'))
    for oc, lab in (('slope_s1', 'within-session-1 slope (runs 1..12)'), ('gain_s2_s1', 'session-2 minus session-1 mean PVC'),
                    ('logslope', 'log-run-index slope'), ('last_first', 'last 6 minus first 6 runs'), ('slope_within_sa', 'session-aware within-session slope'),
                    ('sess_effect_sa', 'session-aware session-2 effect'), ('slope_s1_LR', 'within-S1 slope LR'), ('slope_s1_UD', 'within-S1 slope UD'),
                    ('gain_LR', 'gain LR'), ('gain_UD', 'gain UD')):
        for pc, pl in (('frontal_alpha', 'rest alpha'), ('frontal_alpha_iti', 'ITI alpha'), ('frontal_delta', 'rest delta'), ('frontal_delta_iti', 'ITI delta')):
            out.append(corr_row(D[pc], D[oc], f'EXPL {pl} vs {lab}'))
    # within-session-1 slope can use all subjects with session 1 (incl. S06/S15/S25)
    A = T[T.slope_s1.notna() & T.frontal_alpha.notna()]
    out.append(corr_row(A.frontal_alpha, A.slope_s1, 'EXPL rest alpha vs within-S1 slope, all subjects with S1'))
    out.append(corr_row(A.frontal_alpha_iti, A.slope_s1, 'EXPL ITI alpha vs within-S1 slope, all subjects with S1'))
    # sensitivity: add single-session subjects' 12-run slope (z-scored separately? no: raw pp/run)
    Sx = T[T.frontal_alpha.notna()].copy(); Sx['sl'] = np.where(Sx.primary_included, Sx.slope, Sx.slope_single)
    out.append(corr_row(Sx.frontal_alpha, Sx.sl, 'SENS rest alpha vs slope incl. single-session subjects (12-run slope)'))
    out.append(corr_row(D.base, D.slope, 'baseline PVC (S1 part 1) vs slope'))
    out.append(corr_row(D.frontal_alpha, D.base, 'rest frontal alpha vs baseline PVC'))
    out.append(corr_row(D.frontal_alpha_iti, D.base, 'ITI frontal alpha vs baseline PVC'))
    out.append(corr_row(D.frontal_alpha, D.mean_perf, 'rest frontal alpha vs mean PVC'))
    out.append(corr_row(D.frontal_alpha, D.frontal_alpha_iti, 'rest vs ITI frontal alpha (agreement)'))
    for g, nm in ((1, 'S1 meditation (MM+MC)'), (0, 'S1 control (CM)')):
        d = D[D.s1_meditation == g]; out.append(corr_row(d.frontal_alpha, d.slope, f'EXPL rest alpha vs slope, {nm} only'))
    R = pd.DataFrame(out); R.to_csv(f"{ROOT}/results/correlations.csv", index=False)
    pd.set_option('display.width', 250, 'display.max_colwidth', 100); print(R.round(3).to_string())
    # regressions
    reg = {}
    for name, xs, dm, yv in (('alpha', ['frontal_alpha'], (), 'slope'), ('alpha+base', ['frontal_alpha', 'base'], (), 'slope'),
                             ('alpha+base+group3', ['frontal_alpha', 'base'], ('group',), 'slope'),
                             ('alpha+base+s1med', ['frontal_alpha', 'base', 's1_meditation'], (), 'slope'),
                             ('ITIalpha+base+group3', ['frontal_alpha_iti', 'base'], ('group',), 'slope'),
                             ('delta+base+group3', ['frontal_delta', 'base'], ('group',), 'slope'),
                             ('ITIdelta+base+group3', ['frontal_delta_iti', 'base'], ('group',), 'slope'),
                             ('LR: alpha+baseLR+group3', ['frontal_alpha', 'base_LR'], ('group',), 'slope_LR'),
                             ('UD: alpha+baseUD+group3', ['frontal_alpha', 'base_UD'], ('group',), 'slope_UD'),
                             ('gain: alpha+base+group3', ['frontal_alpha', 'base'], ('group',), 'gain_s2_s1'),
                             ('slope_s1: alpha+base+s1med', ['frontal_alpha', 'base', 's1_meditation'], (), 'slope_s1')):
        f = ols(D, yv, xs, dm)
        reg[name] = dict(y=yv, n=int(f.nobs), r2=f.rsquared, beta=f.params.round(3).to_dict(), p=f.pvalues.round(4).to_dict(),
                         ci=dict(zip(f.params.index, f.conf_int().round(3).values.tolist())))
        print(name, json.dumps(reg[name], default=float))
    json.dump(reg, open(f"{ROOT}/results/regressions.json", 'w'), indent=1, default=float)
    # channel maps (rest CAR; and ITI)
    CM = {}
    for key, b in (('rest_car', 'alpha'), ('rest_car', 'delta'), ('iti_car', 'alpha'), ('iti_car', 'delta13')):
        Aa = np.array([PRED[int(s[1:])][key][b] for s in D.subject]); y = D.slope.values.astype(float)
        rr, pp = np.full(62, np.nan), np.full(62, np.nan)
        for c in range(62):
            m = ~np.isnan(Aa[:, c])
            if m.sum() > 10: rr[c], pp[c] = stats.pearsonr(Aa[m, c], y[m])
        v = ~np.isnan(pp); q = np.full(62, np.nan); order = np.argsort(pp[v]); pv = pp[v][order]
        qv = np.minimum.accumulate((pv * v.sum() / (np.arange(len(pv)) + 1))[::-1])[::-1]; tmp = np.empty(len(pv)); tmp[order] = np.minimum(qv, 1); q[v] = tmp
        Af = np.where(np.isnan(Aa), np.nanmean(Aa, 0), Aa); Z = (Af - Af.mean(0)) / Af.std(0); mx = []
        for _ in range(5000):
            yp = rng.permutation(y); mx.append(np.max(np.abs((Z * ((yp - yp.mean()) / yp.std())[:, None]).mean(0))))
        mx = np.array(mx); pmax = [np.mean(mx >= abs(r)) if not np.isnan(r) else np.nan for r in rr]
        nm = f"{key.split('_')[0]}_{b}"
        CM[nm] = pd.DataFrame(dict(ch=LAB, r=rr, p=pp, q_fdr=q, p_maxperm=pmax)); CM[nm].to_csv(f"{ROOT}/results/chanmap_{nm}.csv", index=False)
        print(nm, 'max|r|=%.2f at %s, min p=%.3f, min q=%.2f, min p_maxperm=%.2f' % (np.nanmax(np.abs(rr)), LAB[int(np.nanargmax(np.abs(rr)))], np.nanmin(pp), np.nanmin(q), np.nanmin(pmax)))
    # ---- figures ----
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, mne
    col = D.group.map({'MM': 'tab:green', 'MC': 'tab:blue', 'CM': 'tab:orange'})
    iti = R.iloc[1]
    fig, ax = plt.subplots(1, 4, figsize=(19, 4.3))
    for a, xcol, ttl, rr_ in ((ax[0], 'frontal_alpha', 'PRIMARY rest', prim), (ax[1], 'frontal_alpha_iti', 'Secondary ITI (Stieger def.)', iti)):
        a.scatter(D[xcol], D.slope, c=col); b_, a_ = np.polyfit(D[xcol], D.slope, 1); xx = np.linspace(D[xcol].min(), D[xcol].max(), 10); a.plot(xx, a_ + b_ * xx, 'k-')
        a.set(xlabel=f'Session-1 frontal log10 alpha ({xcol.split("_")[-1] if "iti" in xcol else "rest, eyes open"})', ylabel='PVC slope (pp/run, runs 1..24)',
              title=f"{ttl}: r={rr_['r']:.2f} [{rr_['ci_lo']:.2f},{rr_['ci_hi']:.2f}] p={rr_['p']:.3f} n={rr_['n']}")
    ax[2].scatter(D.frontal_delta, D.slope, c=col); ax[2].set(xlabel='rest frontal log10 delta (1-4 Hz)', ylabel='slope', title='Exploratory: delta')
    ax[3].scatter(D.base, D.slope, c=col); ax[3].set(xlabel='baseline PVC (S1 part 1, %)', ylabel='slope', title='Baseline vs slope (green MM, blue MC, orange CM)')
    plt.tight_layout(); plt.savefig(f"{ROOT}/figures/primary_scatter.png", dpi=130); plt.close()
    try:
        mont = mne.channels.make_standard_montage('standard_1005'); pos = {k.upper(): v for k, v in mont.get_positions()['ch_pos'].items()}
        keep = [i for i, c in enumerate(LAB) if c in pos]; xy = np.array([pos[LAB[i]][:2] for i in keep])
        fig, ax = plt.subplots(1, 4, figsize=(17, 4.5))
        for a, nm in zip(ax, CM):
            im, _ = mne.viz.plot_topomap(np.nan_to_num(CM[nm].r.values)[keep], xy, axes=a, show=False, vlim=(-.6, .6), cmap='RdBu_r', sensors=True)
            a.set_title(f'{nm}: r(log power, slope)\nFDR-sig ch={int((CM[nm].q_fdr < .05).sum())}')
        fig.colorbar(im, ax=ax, shrink=.7, label='Pearson r'); plt.savefig(f"{ROOT}/figures/channel_map.png", dpi=130); plt.close()
    except Exception as e: print('topomap failed', e)
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.2))
    bb = beh[beh.reliable & beh.subj.isin([int(s[1:]) for s in D.subject])]
    for tk, c in (('LR', 'tab:red'), ('UD', 'tab:purple')):
        g = bb[bb.task == tk].groupby('run_global').pvc; ax[0].errorbar(g.mean().index, g.mean(), g.sem(), color=c, fmt='o-', label=tk)
    for xv in (6.5, 18.5): ax[0].axvline(xv, color='gray', ls=':')
    ax[0].axvline(12.5, color='k'); ax[0].legend(); ax[0].set(xlabel='run (global; dotted=intervention, solid=session break)', ylabel='PVC %', title=f'Group learning curves (n={len(D)})')
    ax[1].hist(D.slope, 15); ax[1].set(xlabel='slope (pp/run)', title=f'Primary slope: mean={D.slope.mean():.2f}, sd={D.slope.std():.2f}')
    for gname, c in (('MM', 'tab:green'), ('MC', 'tab:blue'), ('CM', 'tab:orange')):
        ss = [int(s[1:]) for s in D[D.group == gname].subject]; g = bb[bb.subj.isin(ss)].groupby('run_global').pvc.mean(); ax[2].plot(g.index, g.values, 'o-', color=c, label=f'{gname} (n={len(ss)})')
    ax[2].legend(); ax[2].set(xlabel='run', ylabel='PVC %', title='By group (LR+UD)')
    plt.tight_layout(); plt.savefig(f"{ROOT}/figures/learning_curves.png", dpi=130); plt.close()
    print('primary n', len(D), 'slope mean/sd', D.slope.mean(), D.slope.std(), 'group slope t-test p', stats.ttest_1samp(D.slope, 0).pvalue)
