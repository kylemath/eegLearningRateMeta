"""Interim report pipeline: team result tables -> statistics -> LaTeX macros/tables + figures -> PDF.

Run:  /private/tmp/claude-501/venv/bin/python paper/build.py
Reads only the per-team result files (subject tables, saved spectra); never raw EEG.
Writes paper/generated/*.tex, paper/figures/*, and compiles paper/paper.tex -> paper/paper.pdf.
"""
import json, os, shutil, subprocess, sys
import numpy as np, pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt

ROOT = '/Users/kylemathewson/eegLearn'
P = f'{ROOT}/paper'; GEN = f'{P}/generated'; FIG = f'{P}/figures'
os.makedirs(GEN, exist_ok=True); os.makedirs(FIG, exist_ok=True)
rng = np.random.default_rng(2012)
NBOOT = 10000
ORIG_R, ORIG_PARTIAL = 0.46, 0.39            # Mathewson et al. 2012: raw alpha (mines) vs learning rate; partial | initial score

# ---------------------------------------------------------------- statistics helpers
def boot(x, y, fn):
    idx = rng.integers(0, len(x), (NBOOT, len(x)))
    v = np.array([fn(x[i], y[i]) for i in idx]); return np.nanpercentile(v, [2.5, 97.5])

pear = lambda a, b: stats.pearsonr(a, b)[0]

def resid(v, c):
    X = np.column_stack([np.ones(len(c)), c]); return v - X @ np.linalg.lstsq(X, v, rcond=None)[0]

def pcor(x, y, c): return pear(resid(x, c), resid(y, c))

def simple(x, y):
    m = ~(np.isnan(x) | np.isnan(y)); x, y = x[m], y[m]
    r, p = stats.pearsonr(x, y); lo, hi = boot(x, y, pear)
    return dict(n=len(x), r=r, p=p, lo=lo, hi=hi)

def partial(x, y, c):
    m = ~(np.isnan(x) | np.isnan(y) | np.isnan(c)); x, y, c = x[m], y[m], c[m]; n = len(x)
    r = pcor(x, y, c); t = r * np.sqrt((n - 3) / (1 - r ** 2)); p = 2 * stats.t.sf(abs(t), n - 3)
    idx = rng.integers(0, n, (NBOOT, n)); v = np.array([pcor(x[i], y[i], c[i]) for i in idx])
    lo, hi = np.nanpercentile(v, [2.5, 97.5]); return dict(n=n, r=r, p=p, lo=lo, hi=hi)

def meta(rs, ns, k_cov=0):
    """DerSimonian-Laird random-effects on Fisher z; var = 1/(n-3-k_cov)."""
    z = np.arctanh(rs); v = 1 / (np.asarray(ns) - 3 - k_cov); w = 1 / v
    zf = (w * z).sum() / w.sum(); Q = (w * (z - zf) ** 2).sum(); df = len(z) - 1
    tau2 = max(0, (Q - df) / (w.sum() - (w ** 2).sum() / w.sum())); wr = 1 / (v + tau2)
    zr = (wr * z).sum() / wr.sum(); se = np.sqrt(1 / wr.sum())
    return dict(r=np.tanh(zr), lo=np.tanh(zr - 1.96 * se), hi=np.tanh(zr + 1.96 * se),
                p=2 * stats.norm.sf(abs(zr / se)), I2=max(0, (Q - df) / Q) if Q > 0 else 0, Q=Q, Qp=stats.chi2.sf(Q, df),
                n=int(np.sum(ns)), k=len(z))

# ---------------------------------------------------------------- round 1 (COMMON_SPEC: CAR, absolute log10 8-12 Hz, frontal ROI)
T = lambda d, f='subject_table.csv': pd.read_csv(f'{ROOT}/eeg_replication_{d}/results/{f}')
R1 = [  # name, table, predictor (absolute), slope, family, task, EEG source, verdict
    ('Stieger 2021', T('stieger', 'subject_table_primary.csv'), 'frontal_alpha', 'BCI', 'SMR-BCI cursor, 6--10 sessions over weeks', 'inter-trial'),
    ('Kim 2022', T('kim'), 'frontal_alpha', 'BCI', 'SMR-BCI cursor, 2 sessions', 'eyes-open rest'),
    ('Forenzo 2023', T('forenzo'), 'frontal_alpha', 'BCI', 'MI/attention BCI, 5 days', 'pre-cue (task)'),
    ('Wang 2026', T('wang'), 'frontal_alpha', 'BCI', 'MI-BCI, adaptive decoders, 2 sessions', 'task trials'),
    ('COG-BCI (MATB)', T('cogbci'), 'frontal_alpha', 'non-BCI', 'NASA MATB-II, 3 weekly sessions', 'eyes-closed rest'),
    ('Surgical (FLS)', T('surgical'), 'frontal_alpha_abs', 'non-BCI', 'laparoscopic skills, 5 attempts', 'first-attempt task'),
    ('Reaching (VML)', T('reaching'), 'frontal_alpha', 'non-BCI', '3D reaching, 1 session', 'eyes-open rest'),
]
rows1 = []
for name, t, xc, fam, task, src in R1:
    s = simple(t[xc].values.astype(float), t['slope'].values.astype(float))
    rows1.append(dict(dataset=name, family=fam, task=task, source=src, **s))
r1 = pd.DataFrame(rows1)
m1_all = meta(r1.r.values, r1.n.values)
m1_bci = meta(r1[r1.family == 'BCI'].r.values, r1[r1.family == 'BCI'].n.values)
m1_non = meta(r1[r1.family != 'BCI'].r.values, r1[r1.family != 'BCI'].n.values)
pooled = json.load(open(f'{ROOT}/eeg_replication_helab_pooled/results/pooled_results.json'))
helab = pooled['primary']['meta']['random']; helab_loo = pooled['leave_one_out']

# ---------------------------------------------------------------- round 2 (PROTOCOL2012_SPEC: (near-)mastoid ref, 7-12 Hz, ln-time learning rate, partial | initial)
def r2table(d):
    t = pd.read_csv(f'{ROOT}/eeg_replication_{d}/round2/results/subject_table_round2.csv')
    if 'primary' in t.columns: t = t[t.primary.astype(bool)]
    return t
R2 = [('Kim 2022', r2table('kim'), 'TP7/TP8 (M1/M2 not recorded)'),
      ('Forenzo 2023', r2table('forenzo'), 'TP7/TP8 (M1/M2 unusable)'),
      ('COG-BCI (MATB)', r2table('cogbci'), 'TP7/TP8 (no mastoids)'),
      ('Reaching (VML)', r2table('reaching'), 'TP9/TP10 (true mastoids)')]
PRED2 = [('alpha_all_mastoid', 'All channels, mastoid ref (primary)'), ('alpha_F3_mastoid', 'F3, mastoid ref'),
         ('alpha_frontal_mastoid', 'Frontal ROI, mastoid ref'), ('alpha_all_car', 'All channels, average ref')]
FO2 = [('ap_offset_all', 'aperiodic offset'), ('ap_exponent_all', 'aperiodic exponent'),
       ('ap_at10_all', 'aperiodic power at 10 Hz'), ('periodic_alpha_all', 'periodic alpha (above 1/f)')]
rows2 = []
for name, t, ref in R2:
    y, c = t.lr_log.values.astype(float), t.init_perf.values.astype(float)
    for col, lab in PRED2 + FO2:
        pr = partial(t[col].values.astype(float), y, c); sr = simple(t[col].values.astype(float), y)
        rows2.append(dict(dataset=name, ref=ref, pred=col, label=lab, **pr, r_simple=sr['r'], p_simple=sr['p']))
r2 = pd.DataFrame(rows2)
prim2 = r2[r2.pred == 'alpha_all_mastoid']
m2 = meta(prim2.r.values, prim2.n.values, k_cov=1)
m2_front = meta(r2[r2.pred == 'alpha_frontal_mastoid'].r.values, r2[r2.pred == 'alpha_frontal_mastoid'].n.values, k_cov=1)
ref_agree = {name: np.corrcoef(t.alpha_all_mastoid, t.alpha_all_car)[0, 1] for name, t, _ in R2}

# ---------------------------------------------------------------- Wang aperiodic/periodic decomposition (06_fooof.py outputs)
wu = pd.read_csv(f'{ROOT}/eeg_replication_wang/results/fooof_unique_variance.csv')
wu = wu[~wu.ctrl_baseline.astype(bool)].set_index('roi')
wc = pd.read_csv(f'{ROOT}/eeg_replication_wang/results/fooof_correlations.csv')

# ---------------------------------------------------------------- LaTeX macros
fmt = lambda v, d=2: (f'{v:.{d}f}').replace('-0.', r'\ensuremath{-}.').replace('0.', '.') if abs(v) < 1 else f'{v:.{d}f}'
fp = lambda p: '$<$.001' if p < .001 else fmt(p, 3)
cmd = lambda k: ''.join(ch for ch in k.title() if ch.isalpha())
mac = {}
def add_r(key, d, rk='r'):
    mac[key + 'R'] = fmt(d[rk]); mac[key + 'Lo'] = fmt(d['lo']); mac[key + 'Hi'] = fmt(d['hi']); mac[key + 'P'] = fp(d['p'])
    if 'n' in d: mac[key + 'N'] = str(int(d['n']))
add_r('MetaAll', m1_all); add_r('MetaBci', m1_bci); add_r('MetaNon', m1_non); add_r('HeLab', dict(helab, n=159))
add_r('MetaTwo', m2); add_r('MetaTwoFront', m2_front)
mac['MetaAllIsq'] = f"{100 * m1_all['I2']:.0f}"; mac['MetaTwoIsq'] = f"{100 * m2['I2']:.0f}"
for k, v in helab_loo.items(): mac['HeLabLoo' + cmd(k)] = fmt(v['r']); mac['HeLabLoo' + cmd(k) + 'P'] = fp(v['p'])
for _, row in r1.iterrows(): add_r('One' + cmd(row.dataset.split()[0]), row)
for _, row in prim2.iterrows(): add_r('Two' + cmd(row.dataset.split()[0]), row)
for k, v in ref_agree.items(): mac['RefAgree' + cmd(k.split()[0])] = fmt(v)
for roi, key in [('all channels', 'All'), ('frontal', 'Front'), ('T7', 'Tseven'), ('F3', 'Fthree')]:
    w = wu.loc[roi]
    mac[f'Wang{key}UniqueAp'] = f"{100 * w.unique_ap:.1f}"; mac[f'Wang{key}UniqueApP'] = fp(w.p_ap)
    mac[f'Wang{key}UniquePer'] = f"{100 * w.unique_per:.1f}"; mac[f'Wang{key}UniquePerP'] = fp(w.p_per)
    mac[f'Wang{key}Both'] = f"{100 * w.R2_both:.1f}"
for (roi, prm), key in {('all channels', 'aperiodic power at 10 Hz'): 'WangAllApTen', ('all channels', 'periodic alpha (8-12 Hz above 1/f)'): 'WangAllPer',
                        ('all channels', 'aperiodic offset (flat shift)'): 'WangAllOff', ('all channels', 'aperiodic exponent (1/f slope)'): 'WangAllExp',
                        ('frontal', 'aperiodic power at 10 Hz'): 'WangFrontApTen', ('frontal', 'periodic alpha (8-12 Hz above 1/f)'): 'WangFrontPer'}.items():
    mac[key] = fmt(wc[(wc.roi == roi) & (wc.param == prm)].r.iloc[0])
mac['OrigR'] = fmt(ORIG_R); mac['OrigPartial'] = fmt(ORIG_PARTIAL); mac['NDatasets'] = str(len(r1)); mac['NTotal'] = str(int(r1.n.sum()))
with open(f'{GEN}/macros.tex', 'w') as f:
    f.write('% generated by paper/build.py -- do not edit\n')
    for k, v in mac.items(): f.write(f'\\newcommand{{\\{k}}}{{{v}}}\n')

# ---------------------------------------------------------------- LaTeX tables
def ci(r): return f"{fmt(r['r'])} [{fmt(r['lo'])}, {fmt(r['hi'])}]"
with open(f'{GEN}/table_round1.tex', 'w') as f:
    f.write('\\begin{tabular}{@{}llllrl@{}}\n\\toprule\nDataset & Task / learning horizon & Session-1 EEG & $n$ & $r$ [95\\% CI] & $p$\\\\\n\\midrule\n')
    for _, row in r1.iterrows():
        f.write(f"{row.dataset} & {row.task} & {row.source} & {row.n} & {ci(row)} & {fp(row.p)}\\\\\n")
    f.write('\\midrule\n')
    for lab, m in [('Random effects, all datasets', m1_all), ('Random effects, BCI datasets', m1_bci), ('Random effects, non-BCI datasets', m1_non)]:
        f.write(f"\\multicolumn{{3}}{{l}}{{{lab}}} & {m['n']} & {ci(m)} & {fp(m['p'])}\\\\\n")
    f.write('\\bottomrule\n\\end{tabular}\n')
with open(f'{GEN}/table_round2.tex', 'w') as f:
    f.write('\\begin{tabular}{@{}lllrll@{}}\n\\toprule\nDataset & Reference & Predictor & $n$ & partial $r$ [95\\% CI] & $p$\\\\\n\\midrule\n')
    for name, _, ref in R2:
        sub = r2[(r2.dataset == name) & r2.pred.isin([c for c, _ in PRED2])]
        for j, (_, row) in enumerate(sub.iterrows()):
            f.write(f"{name if j == 0 else ''} & {ref if j == 0 else ''} & {row.label} & {row.n} & {ci(row)} & {fp(row.p)}\\\\\n")
        f.write('\\addlinespace\n')
    f.write(f"\\multicolumn{{3}}{{l}}{{Random effects, primary (all channels, mastoid ref)}} & {m2['n']} & {ci(m2)} & {fp(m2['p'])}\\\\\n")
    f.write('\\bottomrule\n\\end{tabular}\n')
with open(f'{GEN}/table_fooof2.tex', 'w') as f:
    f.write('\\begin{tabular}{@{}l' + 'r' * len(R2) + '@{}}\n\\toprule\nParameter (all channels) & ' +
            ' & '.join(n for n, _, _ in R2) + '\\\\\n\\midrule\n')
    for col, lab in FO2:
        cells = []
        for name, _, _ in R2:
            row = r2[(r2.dataset == name) & (r2.pred == col)].iloc[0]
            cells.append(fmt(row.r) + ('$^*$' if row.p < .05 else ''))
        f.write(f"{lab} & " + ' & '.join(cells) + '\\\\\n')
    f.write('\\bottomrule\n\\end{tabular}\n')

# ---------------------------------------------------------------- figures (light theme for print)
plt.style.use('default'); plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
def forest(ax, labels, rs, los, his, pooled_rows, ref_line, xlabel):
    y = np.arange(len(labels))[::-1] + len(pooled_rows) + 1
    for yy, r, lo, hi in zip(y, rs, los, his): ax.errorbar(r, yy, xerr=[[r - lo], [hi - r]], fmt='s', color='k', ms=5, capsize=2)
    for j, (lab, m, col) in enumerate(pooled_rows):
        ax.errorbar(m['r'], len(pooled_rows) - j - 1 + .5, xerr=[[m['r'] - m['lo']], [m['hi'] - m['r']]], fmt='D', color=col, ms=6, capsize=2)
        labels = labels + [lab]
    ax.set_yticks(list(y) + [len(pooled_rows) - j - 1 + .5 for j in range(len(pooled_rows))]); ax.set_yticklabels(labels)
    ax.axvline(0, color='0.5', lw=.8); ax.axvline(ref_line, color='C3', ls='--', lw=1)
    ax.text(ref_line, ax.get_ylim()[1], ' 2012', color='C3', va='top', fontsize=9); ax.set_xlim(-.8, .9); ax.set_xlabel(xlabel)

fig, ax = plt.subplots(figsize=(7, 4.6))
forest(ax, [f'{d} (n={n})' for d, n in zip(r1.dataset, r1.n)], r1.r, r1.lo, r1.hi,
       [('RE: BCI datasets', m1_bci, 'C0'), ('RE: non-BCI datasets', m1_non, 'C2'), ('RE: all datasets', m1_all, 'C3')],
       ORIG_R, 'r (session-1 frontal alpha vs learning slope)')
ax.set_title('Round 1: average reference, frontal 8--12 Hz absolute power'); fig.tight_layout(); fig.savefig(f'{FIG}/fig_forest_round1.pdf'); plt.close(fig)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
for a, col, title in [(ax[0], 'alpha_all_mastoid', 'All channels, (near-)mastoid reference'), (ax[1], 'alpha_frontal_mastoid', 'Frontal ROI, (near-)mastoid reference')]:
    d = r2[r2.pred == col]; m = meta(d.r.values, d.n.values, k_cov=1)
    forest(a, [f'{x} (n={n})' for x, n in zip(d.dataset, d.n)], d.r.values, d.lo.values, d.hi.values,
           [('Random effects', m, 'C3')], ORIG_PARTIAL, 'partial r | initial performance'); a.set_title(title, fontsize=10)
fig.suptitle('Round 2: 2012 protocol (7--12 Hz, ln-time learning rate, initial performance partialled)', fontsize=11)
fig.tight_layout(); fig.savefig(f'{FIG}/fig_forest_round2.pdf'); plt.close(fig)

fig, ax = plt.subplots(figsize=(7, 3.4))
labs = [l for _, l in FO2]; off = np.linspace(-.27, .27, len(R2))
for k, (name, _, _) in enumerate(R2):
    d = r2[(r2.dataset == name) & r2.pred.isin([c for c, _ in FO2])].set_index('pred').loc[[c for c, _ in FO2]]
    yy = np.arange(len(FO2))[::-1] + off[k]
    ax.errorbar(d.r, yy, xerr=[d.r - d.lo, d.hi - d.r], fmt='o', ms=4, capsize=2, label=name)
ax.set_yticks(np.arange(len(FO2))[::-1]); ax.set_yticklabels(labs); ax.axvline(0, color='0.5', lw=.8)
ax.set_xlabel('partial r with learning rate (all channels, mastoid ref)'); ax.legend(fontsize=8, loc='lower right', frameon=False)
ax.set_title('Round 2: aperiodic vs periodic components'); fig.tight_layout(); fig.savefig(f'{FIG}/fig_fooof_round2.pdf'); plt.close(fig)

for src, dst in [('eeg_replication_wang/figures/spectra_1020_slope.png', 'fig_wang_spectra.png'),
                 ('eeg_replication_wang/figures/spectra_1020_r_by_freq.png', 'fig_wang_r_by_freq.png'),
                 ('eeg_replication_wang/figures/fooof_decomposition.png', 'fig_wang_fooof.png')]:
    shutil.copy(f'{ROOT}/{src}', f'{FIG}/{dst}')

r1.to_csv(f'{GEN}/round1_stats.csv', index=False); r2.to_csv(f'{GEN}/round2_stats.csv', index=False)
print('stats + figures written'); print(r1[['dataset', 'n', 'r', 'lo', 'hi', 'p']].round(3).to_string(index=False))
print(prim2[['dataset', 'n', 'r', 'lo', 'hi', 'p']].round(3).to_string(index=False)); print('meta round2', {k: round(v, 3) for k, v in m2.items()})

# ---------------------------------------------------------------- compile
if '--no-pdf' not in sys.argv:
    for _ in range(2):
        res = subprocess.run(['/Library/TeX/texbin/pdflatex', '-interaction=nonstopmode', '-halt-on-error', 'paper.tex'],
                             cwd=P, capture_output=True, text=True)
        if res.returncode: print(res.stdout[-3000:]); sys.exit('LaTeX failed')
    print('built', f'{P}/paper.pdf')
