"""Reliability, power, ceiling, QC checks; COMMON_SPEC subject_table.csv; secondary (exploratory) da Vinci RAS analysis.
Run after 02_analyze.py."""
import sys, os, glob, numpy as np, pandas as pd, importlib
from scipy import stats
sys.path.insert(0, os.path.dirname(__file__))
a = importlib.import_module('02_analyze')
ROOT, R, F = a.ROOT, a.R, a.F
log = open(f"{R}/checks_stdout.txt", 'w')
def pr(*x):
    s = ' '.join(str(v) for v in x); print(s); log.write(s + '\n')
D = pd.read_csv(f"{R}/subject_table_primary.csv", index_col=0)
E, beh, T3 = a.E, a.beh, a.T3

# 1. predictor reliability
r = stats.pearsonr(D.frontal_alpha_odd, D.frontal_alpha_even)[0]
pr(f"[rel] frontal rel. alpha split-half (odd/even 2-s epochs) r={r:.3f}, Spearman-Brown={2*r/(1+r):.3f}, n={len(D)}")
e1 = E[E.att == 1].pivot(index='subj', columns='task', values='frontal_alpha')
c = e1.corr(); pr("[rel] attempt-1 rel. frontal alpha, correlation between tasks (different recordings, same visit):\n" + c.round(2).to_string())
k = e1.dropna(); C = np.cov(k.values.T); kk = C.shape[0]
pr(f"[rel] Cronbach alpha of the 3-task mean predictor = {kk/(kk-1)*(1-np.trace(C)/C.sum()):.3f} (n={len(k)})")
eabs = E[E.att == 1].pivot(index='subj', columns='task', values='frontal_alpha_abs')
pr("[rel] attempt-1 ABSOLUTE frontal alpha, between-task correlation (shows the scaling problem):\n" + eabs.corr().round(2).to_string())
# 2. outcome reliability (inter-task consistency of z-slopes)
W = T3.pivot(index='subj', columns='task', values='slope_z')
pr("[rel] task-wise z-slope correlations between tasks:\n" + W.corr().round(2).to_string() + f"\n n pairs: {W.notna().astype(int).T.dot(W.notna().astype(int)).values.tolist()}")
k = W.dropna(); C = np.cov(k.values.T)
pr(f"[rel] Cronbach alpha of 3-task composite slope = {3/2*(1-np.trace(C)/C.sum()):.3f} (n complete={len(k)})")
# 3. power
for n in (len(D), 25):
    for rr in (.5, .3):
        z = np.arctanh(rr) * np.sqrt(n - 3); pw = 1 - stats.norm.cdf(1.96 - z) + stats.norm.cdf(-1.96 - z)
        pr(f"[power] n={n}, r={rr}: power (two-sided .05) = {pw:.2f}")
zc = stats.norm.ppf(.975) + stats.norm.ppf(.8); pr(f"[power] MDE r at 80% power, n={len(D)}: {np.tanh(zc/np.sqrt(len(D)-3)):.2f}")
# 4. ceiling, learning
ft = T3.copy(); pr(f"[ceiling] subject-tasks with first attempt >= 90% of max: {(ft.first_frac >= .9).sum()} of {len(ft)}; >= 80%: {(ft.first_frac >= .8).sum()}")
for t in (1, 2, 3):
    tt = T3[T3.task == t]
    pr(f"[learning] task {t} ({a.TASKN[t]}): n={len(tt)}, mean raw slope={tt.slope.mean():.3f}/attempt (SD {tt.slope.std():.3f}), one-sample t p={stats.ttest_1samp(tt.slope, 0).pvalue:.4f}; r(first score, slope)={stats.pearsonr(tt['first'], tt.slope)[0]:.2f}")
pr("[learning] mean score by task x attempt:\n" + beh.groupby(['task', 'att']).perf.agg(['mean', 'count']).round(2).unstack(0).to_string())
# 5. sanity: posterior vs frontal relative alpha; regime counts; channel counts
pr(f"[sanity] mean rel. alpha frontal={D.frontal_alpha.mean():.3f}, posterior={D.posterior_alpha.mean():.3f}, paired t p={stats.ttest_rel(D.frontal_alpha, D.posterior_alpha, nan_policy='omit').pvalue:.4f}; r(frontal,posterior)={D[['frontal_alpha','posterior_alpha']].corr().iloc[0,1]:.2f}")
ea = E[E.att == 1]
pr(f"[QC] attempt-1 files: {len(ea)}; raw-like export {int(ea.regime_raw.sum())}, filtered-like {int((1-ea.regime_raw).sum())}; files with no usable frontal value: {int(ea.frontal_alpha.isna().sum())}; frontal fallback used: {int(ea.frontal_fallback.fillna(False).astype(bool).sum())}")
pr(f"[QC] good channels per attempt-1 file: median {ea.n_good.median():.0f}, range {ea.n_good.min()}-{ea.n_good.max()}; canonical frontal channels per file: median {ea.n_frontal.median():.0f}")
pr(f"[QC] all files: {len(E)}; raw-like {int(E.regime_raw.sum())}")
pr("[QC] per-subject regime of attempt-1 files (1=raw-like):\n" + ea.pivot(index='subj', columns='task', values='regime_raw').T.to_string())
pr(f"[QC] spectral exponent 2-40 Hz attempt-1 files: median {ea.expo.median():.2f}, range {ea.expo.min():.2f}..{ea.expo.max():.2f}")
pr(f"[dur] attempt durations (s): median {E.dur.median():.0f}, range {E.dur.min():.0f}-{E.dur.max():.0f}; total EEG per subject (min) median {E.groupby('subj').dur.sum().median()/60:.1f}")

# 6. COMMON_SPEC subject table (one row per FLS subject, all 25)
allS = pd.DataFrame(index=pd.Index(range(1, 26), name='subject'))
P = a.P; O3, O2 = a.O3, a.O2
st = allS.join(O3[['slope', 'n_units', 'n_tasks', 'baseline_perf', 'mean_perf', 'logslope', 'diff', 'hgain', 'time_slope',
                  'slope_raw_peg', 'slope_raw_cut', 'slope_raw_suture', 'max_first_frac']])
st = st.join(P[['frontal_alpha', 'frontal_alpha713', 'frontal_delta', 'posterior_alpha', 'mu_alpha', 'frontal_alpha_abs',
                'n_eeg_files', 'n_frontal_ch', 'regime_raw']].rename(columns={'mu_alpha': 'mu_alpha'}))
st = st.join(a.exp[['ras_hours', 'level']]).join(a.demo[['sex', 'age']])
st['slope_z'] = (st.slope - st.slope.mean()) / st.slope.std()
# baseline/mean perf for excluded 2-attempt subjects too
st['baseline_perf'] = st.baseline_perf.fillna(O2.baseline_perf); st['mean_perf'] = st.mean_perf.fillna(O2.mean_perf)
st['dataset'] = 'physionet_fls_eeg_eye_gaze_1.0.0'; st['unit_type'] = 'attempt'; st['eeg_source'] = 'task'
st['group'] = st.level
st['n_units'] = st.n_units.fillna(O2.n_units)
notes = []
for s, row in st.iterrows():
    n = []
    if pd.isna(row.slope): n.append('excluded from primary: <3 attempts in every task (2-attempt participant); slope NaN')
    else: n.append(f'slope = mean of {int(row.n_tasks)} task-wise z-slopes (>=3 attempts); slope units = SD of task slope')
    n.append('alpha/delta = relative log10(band/1-40 Hz), attempt-1 task EEG, mean over tasks (Amendment 1)')
    if s == 25: n.append('task-2 attempt-1 EEG had no usable channel')
    n.append('experience from Shafiei 2023 Table 1 (ID mapping assumed)')
    notes.append('; '.join(n))
st['notes'] = notes
st = st.reset_index()
cols = ['dataset', 'subject', 'n_units', 'unit_type', 'slope', 'slope_z', 'baseline_perf', 'mean_perf', 'frontal_alpha',
        'frontal_alpha713', 'frontal_delta', 'posterior_alpha', 'mu_alpha', 'eeg_source', 'group', 'notes']
extra = [c for c in st.columns if c not in cols]
st[cols + extra].to_csv(f"{R}/subject_table.csv", index=False)
pr(f"[table] wrote subject_table.csv with {len(st)} rows; primary-analysable rows: {st.slope.notna().sum()}")

# 7. SECONDARY (exploratory): da Vinci RAS simulator dataset (same 25 participants: identical sex/age vectors)
rd = pd.read_csv(f"{ROOT}/data/ras/PerformanceScores.csv", encoding='utf-8-sig')
rd.columns = ['eeg', 'eye', 'subj', 'sex', 'age', 'hand', 'task', 'att', 'perf']
rd.loc[rd.perf > 100, 'perf'] = np.nan
pr(f"[RAS] rows={len(rd)}, subjects={rd.subj.nunique()}, tasks={rd.task.nunique()}; tries>2 rows={int((rd.att > 2).sum())}")
same = (rd.groupby('subj')[['sex', 'age']].first().astype(str).values == a.demo[['sex', 'age']].astype(str).values).all()
pr(f"[RAS] sex/age per subject identical to FLS dataset: {bool(same)}")
w = rd[rd.att.isin([1, 2])].pivot_table(index=['subj', 'task'], columns='att', values='perf').dropna()
w['gain'] = w[2] - w[1]; w['gain_z'] = w.groupby('task').gain.transform(a.zs)
w['first_z'] = w.groupby('task')[1].transform(a.zs)
RO = pd.DataFrame({'ras_gain': w.groupby('subj').gain_z.mean(), 'ras_base': w.groupby('subj').first_z.mean(), 'ras_ntasks': w.groupby('subj').size()})
pr(f"[RAS] mean raw gain try2-try1 = {w.gain.mean():.2f} points (SD {w.gain.std():.2f}); r(first, gain) across subject-tasks = {stats.pearsonr(w[1], w.gain)[0]:.2f}")
# split-half reliability of RAS gain (odd vs even tasks)
odd = w[w.index.get_level_values('task') % 2 == 1].groupby('subj').gain_z.mean(); even = w[w.index.get_level_values('task') % 2 == 0].groupby('subj').gain_z.mean()
rr = stats.pearsonr(odd, even.reindex(odd.index))[0]; pr(f"[RAS] gain split-half (odd/even tasks) r={rr:.2f}, SB={2*rr/(1+rr):.2f}")
ER, CHR = a.eeg_table('ras_cpz'); ER['regime_raw'] = (ER.hf > -2).astype(float); ER.to_csv(f"{R}/eeg_file_features_ras.csv", index=False)
PR1 = ER[(ER.task == 1) & (ER.att == 1)].set_index('subj')[['frontal_alpha', 'frontal_delta', 'frontal_alpha_abs', 'regime_raw', 'n_frontal']]
PR3 = ER[ER.att == 1].groupby('subj')[['frontal_alpha', 'frontal_delta']].mean()
DR = RO.join(PR1.add_prefix('t1_')).join(PR3.add_prefix('t123_')).join(a.exp[['log_ras', 'trained']])
DR = DR.join(P[['frontal_alpha']].rename(columns={'frontal_alpha': 'fls_frontal_alpha'})).join(a.O3[['slope']].rename(columns={'slope': 'fls_slope'}))
DR.to_csv(f"{R}/subject_table_ras.csv")
out = []
out.append(a.corr_row(DR.t1_frontal_alpha, DR.ras_gain, 'RAS-EXPL prereg: RAS task1 try1 rel. frontal alpha vs RAS mean z gain (try2-try1)'))
out.append(a.corr_row(DR.t123_frontal_alpha, DR.ras_gain, 'RAS-EXPL mean of tasks 1-3 try1 rel. frontal alpha vs RAS gain'))
out.append(a.corr_row(DR.t1_frontal_delta, DR.ras_gain, 'RAS-EXPL task1 rel. frontal delta vs RAS gain'))
out.append(a.corr_row(DR.t1_frontal_alpha_abs, DR.ras_gain, 'RAS-EXPL task1 ABSOLUTE frontal alpha vs RAS gain'))
out.append(a.corr_row(DR.fls_frontal_alpha, DR.ras_gain, 'CROSS FLS attempt-1 rel. frontal alpha vs RAS gain'))
out.append(a.corr_row(DR.t1_frontal_alpha, DR.fls_slope, 'CROSS RAS task1 rel. frontal alpha vs FLS slope'))
out.append(a.corr_row(DR.t1_frontal_alpha, DR.fls_frontal_alpha, 'CROSS predictor consistency: RAS vs FLS rel. frontal alpha'))
out.append(a.corr_row(DR.ras_gain, DR.fls_slope, 'CROSS outcome consistency: RAS gain vs FLS slope'))
out.append(a.corr_row(DR.ras_base, DR.ras_gain, 'RAS baseline (try1 z) vs gain'))
reg = a.ols(DR, 'ras_gain', ['t1_frontal_alpha', 'ras_base', 'log_ras'])
pr('[RAS] regression gain ~ alpha + base + exp:', reg)
RT = pd.DataFrame(out); RT.to_csv(f"{R}/correlations_ras.csv", index=False)
pr(RT.round(3).to_string())
pr(f"[RAS] task1 try1 files regime raw-like: {int(PR1.regime_raw.sum())}/{len(PR1)}")
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
ax[0].scatter(DR.t1_frontal_alpha, DR.ras_gain); ax[0].set(xlabel='RAS task-1 try-1 rel. frontal alpha', ylabel='RAS mean z gain (try2-try1, 27 tasks)', title='Secondary (exploratory): da Vinci')
ax[1].scatter(DR.fls_frontal_alpha, DR.ras_gain); ax[1].set(xlabel='FLS attempt-1 rel. frontal alpha', ylabel='RAS gain', title='Cross-dataset (same people)')
plt.tight_layout(); plt.savefig(f"{F}/ras_secondary.png", dpi=130); plt.close()
log.close()
