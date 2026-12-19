"""Parse MATB behavioural logs (feats/behav/*.mat) and the Database Notebook into per-run component metrics.
Needs Python >= 3.10 with `mat-io` (the COMM sub-task log is a MATLAB `table` object that scipy cannot read;
the notebook dates are MATLAB `datetime` objects). Run e.g. with a py3.11 venv:  python 01b_behav.py
Outputs: results/matb_runs.csv (one row per subject x session x level), results/notebook.csv,
         results/matb_events_sysmon.csv, results/matb_events_comm.csv (raw event logs for audit)."""
import glob, os, re, json, warnings, numpy as np, pandas as pd
from matio import load_from_mat
warnings.filterwarnings('ignore')
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.makedirs(f"{ROOT}/results", exist_ok=True)
TASKNUM = {1: 'PVT', 2: 'Flanker', 3: 'TwoBack', 4: 'OneBack', 5: 'ZeroBack', 6: 'MATB_Easy', 7: 'MATB_Med', 8: 'MATB_Diff'}
RESMAN_TARGET = 2500.0   # MATB-II main-tank target level
SYSMON_TIMEOUT = 10.0    # s; events answered later than this count as misses (MATB-II default timeout).
# NB: the alarm-ID column is 0 for every event of sub-14 ses-S3 (logging glitch; RTs plausible) -> scored by RT only.


def comm_score(C):
    """Return list of per-message dicts (target, correct). Two log formats exist in the data:
    (a) MATLAB table (sub-01..16, 25..29): Target/Reacted/Correct columns.
    (b) numeric array (sub-17..24): rows [1|-1, radio, MHz, kHz, 0] = target / non-target message,
        rows [3, f1, f2, f3, f4] = radio frequencies after a participant response.
        Target correct if a response row before the next message sets radio `radio` to MHz+kHz/1000;
        non-target correct if no response row follows it before the next message."""
    out = []
    if isinstance(C, pd.DataFrame):
        for _, r in C.iterrows():
            t = bool(r.Target)
            out.append(dict(target=t, correct=bool(r.Reacted and r.Correct) if t else not bool(r.Reacted)))
        return out, 'table'
    A = np.atleast_2d(np.asarray(C, float))
    msgs = [i for i in range(len(A)) if A[i, 0] in (1, -1)]
    for j, i in enumerate(msgs):
        end = msgs[j + 1] if j + 1 < len(msgs) else len(A)
        resp = [A[k] for k in range(i + 1, end) if A[k, 0] == 3]
        t = A[i, 0] == 1
        if t:
            radio, freq = int(A[i, 1]), A[i, 2] + A[i, 3] / 1000
            ok = any(abs(r[radio] - freq) < 2e-3 for r in resp)
        else:
            ok = len(resp) == 0
        out.append(dict(target=t, correct=bool(ok)))
    return out, 'array'


def unwrap(x):
    while isinstance(x, np.ndarray) and x.dtype == object and x.size == 1:
        x = x.ravel()[0]
    return x


def field(s, name):
    return unwrap(s[name]) if isinstance(s, np.ndarray) else s[name]


def get_output(d):
    keys = [k for k in d if not k.startswith('__')]
    o = d[keys[0]]
    o = unwrap(o)
    if isinstance(o, np.ndarray) and o.dtype.names and 'output' in o.dtype.names:
        o = unwrap(o['output'])
    return o


# ---------- notebook ----------
nb = load_from_mat(f"{ROOT}/data/notebook.mat")['notebook'][0, 0]
nrows = []
for i in range(1, 30):
    S = nb[f'SBJ_{i}'][0, 0]
    for k in (1, 2, 3):
        e = S[f'SESS_{k}'][0, 0]
        order = [int(x) for x in np.ravel(unwrap(e['Order']))]
        notes = ''
        if 'Notes' in e.dtype.names and np.size(e['Notes']):
            notes = str(unwrap(e['Notes']))
        r = dict(subject=i, session=k, date=str(np.ravel(unwrap(e['Date']))[0]),
                 interrupted=int(np.ravel(unwrap(e['interrupted']))[0]), notes=notes.strip(),
                 order=' '.join(TASKNUM[o] for o in order))
        for lv in ('MATB_Easy', 'MATB_Med', 'MATB_Diff'):
            r[f'pos_{lv}'] = [TASKNUM[o] for o in order].index(lv) + 1
        nrows.append(r)
NB = pd.DataFrame(nrows)
NB['date'] = pd.to_datetime(NB['date'])
NB['days_from_s1'] = NB.groupby('subject')['date'].transform(lambda d: (d - d.min()).dt.total_seconds() / 86400)
NB.to_csv(f"{ROOT}/results/notebook.csv", index=False)

# ---------- MATB logs ----------
rows, sysev, comev = [], [], []
for f in sorted(glob.glob(f"{ROOT}/feats/behav/sub-*_ses-S*_MATB_*.mat")):
    s, k, lv = re.findall(r'sub-(\d+)_ses-S(\d)_MATB_(\w+)\.mat', os.path.basename(f))[0]
    s, k = int(s), int(k)
    o = get_output(load_from_mat(f))
    names = o.dtype.names
    r = dict(subject=s, session=k, level=lv, subtasks='+'.join(names))
    if 'TRACK' in names:
        T = np.asarray(field(o, 'TRACK'), float)
        dist = np.sqrt((T ** 2).sum(1))
        r.update(track_n=len(T), track_dist=np.nanmean(dist), track_rms=np.sqrt(np.nanmean(dist ** 2)))
    if 'SYSMON' in names:
        Y = np.asarray(field(o, 'SYSMON'), float).reshape(-1, 2)
        for j, (a, rt) in enumerate(Y): sysev.append(dict(subject=s, session=k, level=lv, ev=j, alarm=a, rt=rt))
        hit = Y[:, 1] <= SYSMON_TIMEOUT
        r.update(sysmon_n=len(Y), sysmon_acc=hit.mean(), sysmon_rt=np.median(Y[hit, 1]) if hit.any() else np.nan,
                 sysmon_rt_all=np.median(Y[:, 1]))
    if 'RESMAN' in names:
        R = np.asarray(field(o, 'RESMAN'), float)
        r.update(resman_n=len(R), resman_dev=np.nanmean(np.abs(R - RESMAN_TARGET)),
                 resman_A=np.nanmean(R[:, 0]), resman_B=np.nanmean(R[:, 1]))
    if 'COMM' in names:
        C = field(o, 'COMM')
        ev, fmt = comm_score(C)
        E = pd.DataFrame(ev); E['subject'], E['session'], E['level'], E['fmt'] = s, k, lv, fmt; E['ev'] = np.arange(len(E))
        comev.append(E)
        r.update(comm_n=len(E), comm_ntarget=int(E.target.sum()), comm_acc=E.correct.mean(), comm_fmt=fmt)
    rows.append(r)
RUNS = pd.DataFrame(rows)
SY = pd.DataFrame(sysev); SY.to_csv(f"{ROOT}/results/matb_events_sysmon.csv", index=False)
CO = pd.concat(comev, ignore_index=True); CO.to_csv(f"{ROOT}/results/matb_events_comm.csv", index=False)
RUNS.to_csv(f"{ROOT}/results/matb_runs_raw.csv", index=False)
print(RUNS.groupby('level').size(), RUNS.describe().T.round(3).to_string())
