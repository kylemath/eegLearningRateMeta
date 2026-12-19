"""Pooled He-lab test (see ../PREREG.md): random-effects meta-analysis + individual-level pooled regression."""
import json
import numpy as np, pandas as pd
from scipy import stats
import statsmodels.api as sm

ROOT = '/Users/kylemathewson/eegLearn/'
OUT = ROOT + 'eeg_replication_helab_pooled/results/'
rng = np.random.default_rng(0)


def load(pred='iti_alpha'):
    st = pd.read_csv(ROOT + 'eeg_replication_stieger/results/subject_table_primary.csv')
    ki = pd.read_csv(ROOT + 'eeg_replication_kim/results/subject_table.csv')
    fo = pd.read_csv(ROOT + 'eeg_replication_forenzo/results/subject_table.csv')
    wa = pd.read_csv(ROOT + 'eeg_replication_wang/results/subject_table.csv')
    cols = {  # dataset: (table, iti_alpha, delta13, own_primary_alpha, baseline)
        'Stieger': (st, 'frontal_alpha', 'frontal_delta', 'frontal_alpha', 'base'),
        'Kim': (ki, 'frontal_alpha_iti', 'frontal_delta_iti', 'frontal_alpha', 'baseline_perf'),
        'Forenzo': (fo, 'frontal_alpha_iti', 'frontal_delta13_iti', 'frontal_alpha', 'baseline_perf'),
        'Wang': (wa, 'frontal_alpha_iti', 'frontal_delta_iti', 'frontal_alpha', 'baseline_perf'),
    }
    k = {'iti_alpha': 1, 'delta13': 2, 'own_alpha': 3}[pred]
    rows = []
    for name, c in cols.items():
        t = c[0]
        d = pd.DataFrame({'dataset': name, 'x': t[c[k]], 'y': t['slope'], 'base': t[c[4]]}).dropna()
        for v in ('x', 'y', 'base'):
            d[v + 'z'] = (d[v] - d[v].mean()) / d[v].std(ddof=1)
        rows.append(d)
    return pd.concat(rows, ignore_index=True)


def meta(D):
    per = []
    for name, d in D.groupby('dataset', sort=False):
        r, p = stats.pearsonr(d.x, d.y)
        per.append(dict(dataset=name, n=len(d), r=r, p=p))
    per = pd.DataFrame(per)
    z = np.arctanh(per.r); v = 1 / (per.n - 3); w = 1 / v
    zf = (w * z).sum() / w.sum(); sef = np.sqrt(1 / w.sum())
    Q = (w * (z - zf) ** 2).sum(); dfq = len(z) - 1
    C = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (Q - dfq) / C)
    wr = 1 / (v + tau2); zr = (wr * z).sum() / wr.sum(); ser = np.sqrt(1 / wr.sum())
    I2 = max(0.0, (Q - dfq) / Q) if Q > 0 else 0.0
    res = lambda zz, se: dict(r=np.tanh(zz), lo=np.tanh(zz - 1.96 * se), hi=np.tanh(zz + 1.96 * se),
                              p=2 * stats.norm.sf(abs(zz / se)))
    return per, dict(random=res(zr, ser), fixed=res(zf, sef), Q=Q, Q_p=stats.chi2.sf(Q, dfq), tau2=tau2, I2=I2,
                     n_total=int(per.n.sum()))


def pooled_reg(D, with_base):
    X = D[['xz', 'basez']] if with_base else D[['xz']]
    m = sm.OLS(D.yz, sm.add_constant(X)).fit()
    b = m.params['xz']
    # permutation within dataset
    null = np.empty(10000)
    for i in range(10000):
        Dp = D.copy()
        Dp['xz'] = D.groupby('dataset')['xz'].transform(lambda s: rng.permutation(s.values))
        Xp = Dp[['xz', 'basez']] if with_base else Dp[['xz']]
        null[i] = sm.OLS(Dp.yz, sm.add_constant(Xp)).fit().params['xz']
    return dict(beta=b, se=m.bse['xz'], p_ols=m.pvalues['xz'], p_perm=float((np.abs(null) >= abs(b)).mean()),
                n=int(len(D)), ci=list(m.conf_int().loc['xz']))


if __name__ == '__main__':
    out = {}
    D = load('iti_alpha')
    per, m = meta(D)
    print('=== PRIMARY: session-1 ITI frontal alpha vs learning slope ===')
    print(per.round(3).to_string(index=False))
    print(json.dumps(m, indent=1, default=float))
    out['primary'] = dict(per_dataset=per.to_dict('records'), meta=m)
    out['pooled_reg'] = dict(no_base=pooled_reg(D, False), with_base=pooled_reg(D, True))
    print('pooled regression', json.dumps(out['pooled_reg'], indent=1, default=float))
    out['leave_one_out'] = {}
    for ds in D.dataset.unique():
        _, mm = meta(D[D.dataset != ds]); out['leave_one_out'][ds] = mm['random']
    print('LOO', json.dumps(out['leave_one_out'], indent=1, default=float))
    for lab, pred in [('delta13', 'delta13'), ('own_primary_alpha', 'own_alpha')]:
        Dx = load(pred); p2, m2 = meta(Dx)
        out[lab] = dict(per_dataset=p2.to_dict('records'), meta=m2)
        print(f'=== EXPL {lab} ==='); print(p2.round(3).to_string(index=False)); print(json.dumps(m2['random'], default=float))
    _, m3 = meta(D[D.dataset != 'Wang']); out['excl_wang'] = m3
    print('=== EXPL excluding Wang ===', json.dumps(m3['random'], default=float))
    D.to_csv(OUT + 'pooled_subjects.csv', index=False)
    json.dump(out, open(OUT + 'pooled_results.json', 'w'), indent=1, default=float)

    # forest + pooled scatter
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ys = np.arange(len(per))[::-1]
    for y, (_, r) in zip(ys, per.iterrows()):
        se = 1 / np.sqrt(r.n - 3); z = np.arctanh(r.r)
        ax[0].errorbar(r.r, y, xerr=[[r.r - np.tanh(z - 1.96 * se)], [np.tanh(z + 1.96 * se) - r.r]], fmt='s', color='k')
        ax[0].text(1.02, y, f'{r.dataset} (n={r.n})', va='center')
    R = m['random']; ax[0].errorbar(R['r'], -1, xerr=[[R['r'] - R['lo']], [R['hi'] - R['r']]], fmt='D', color='C3')
    ax[0].text(1.02, -1, f'Random effects (n={m["n_total"]})', va='center', color='C3')
    ax[0].axvline(0, color='grey', lw=.8); ax[0].axvline(.5, color='C0', ls='--', lw=.8)
    ax[0].set(xlim=(-1, 1), yticks=[], xlabel='r (session-1 frontal alpha vs learning slope)',
              title='He-lab BCI datasets: forest plot')
    for name, d in D.groupby('dataset', sort=False): ax[1].scatter(d.xz, d.yz, s=14, label=name)
    ax[1].set(xlabel='frontal alpha (z within dataset)', ylabel='learning slope (z within dataset)', title='Pooled subjects')
    ax[1].legend(fontsize=8); fig.tight_layout()
    fig.savefig(ROOT + 'eeg_replication_helab_pooled/figures/forest_pooled.png', dpi=130)
