"""Stream every run-level .mat of the Wang & He KiltHub dataset (article 32293995): fetch the single zip member by
HTTP range requests (code/fetch.py), extract meta + trialInfo + per-trial Welch PSDs, save a small npz in feats/,
delete the raw .mat.  Mirrors eeg_replication_stieger/code/01_extract.py (same filter, Welch settings, CAR rule).

Differences forced by the data format (see PREREG.md):
  * Trials are released segmented to the FEEDBACK period only (BCI2000-style runs: variable 440-6040 samples starting at
    feedback onset; EEGNet-style runs: fixed 5000 samples starting at feedback onset).  No ITI / pre-cue samples exist.
  * Large DC offsets in the raw signal -> each trial is demeaned + linearly detrended before the 0.5 Hz high-pass.
Windows stored per trial: 'all' = whole available trial (>=1000 samples), 'first2' = first 2000 samples (if >=2000).
Usage: python 01_extract_wang.py [nworkers]   (resumable)"""
import json, os, sys, hashlib, traceback, numpy as np
from scipy.signal import welch, butter, sosfiltfilt, detrend
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fetch
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FEATS = f"{ROOT}/feats"; os.makedirs(FEATS, exist_ok=True)
SOS = butter(4, 0.5, 'highpass', fs=1000, output='sos')
NB = 46  # 0..45 Hz at 1 Hz resolution

def psd(x):  # ch x n -> ch x NB
    f, p = welch(x, fs=1000, nperseg=1000, noverlap=500, axis=-1)
    return p[:, :NB].astype(np.float32)

def unwrap(v):
    v = np.asarray(v, dtype=object) if not isinstance(v, np.ndarray) else v
    while isinstance(v, np.ndarray) and v.dtype == object and v.size == 1: v = v.flat[0]
    if isinstance(v, np.ndarray) and v.size == 1: v = v.flat[0]
    return v

def process(member):
    try: return _process(member)
    except Exception as e: return member, 'ERR ' + repr(e) + traceback.format_exc()[-400:]

def _process(member):
    from matio import load_from_mat
    out = f"{FEATS}/{member[:-4].replace('/', '__')}.npz"
    if os.path.exists(out): return member, 'cached'
    path = fetch.fetch(member)
    r = load_from_mat(path)['runData']
    r = r[0, 0] if getattr(r, 'shape', ()) else r
    m = r['meta']; m = m[0, 0] if getattr(m, 'shape', ()) else m
    meta = {}
    for k in m.dtype.names:
        v = m[k]
        if k == 'selected_channels': meta[k] = [str(unwrap(x)) for x in np.ravel(v)]
        else: meta[k] = str(unwrap(v))
    labels = meta['selected_channels']
    ti = r['trialInfo']
    tab = {}
    for c in ti.columns:
        col = ti[c].values
        try: tab['tab_' + c] = col.astype(float)
        except Exception: tab['tab_' + c] = np.array([str(unwrap(x)) for x in col])
    S = r['trialSignal']
    if S.dtype == object:   # cell: one trial per cell, trialLength x ch
        trials = [np.asarray(S.flat[i], float).T for i in range(S.size)]
    else:                   # samples x ch x trials  (matio may give it as samples x ch x trials)
        S = np.asarray(S, float)
        if S.ndim == 2: S = S[:, :, None]
        trials = [S[:, :, i].T for i in range(S.shape[2])]
    nch = len(labels); n = len(trials)
    ref_ok = np.array([l.upper() not in ('CB1', 'CB2') for l in labels])
    P = {k: np.full((n, nch, NB), np.nan, np.float32) for k in ('all_car', 'all_raw', 'first2_car', 'first2_raw')}
    nsamp = np.zeros(n, int); rms = np.full((n, nch), np.nan, np.float32); fp = []
    for i, d in enumerate(trials):
        assert d.shape[0] == nch, d.shape
        nsamp[i] = d.shape[1]
        if i < 3: fp.append(hashlib.md5(np.ascontiguousarray(d[:, :500]).tobytes()).hexdigest())
        if d.shape[1] < 1000 or not np.isfinite(d).all(): continue
        d = detrend(d, axis=1, type='linear')
        d = sosfiltfilt(SOS, d, axis=1)
        dc = d - d[ref_ok].mean(0, keepdims=True)
        P['all_raw'][i] = psd(d); P['all_car'][i] = psd(dc)
        if d.shape[1] >= 2000:
            P['first2_raw'][i] = psd(d[:, :2000]); P['first2_car'][i] = psd(dc[:, :2000])
        rms[i] = d.std(1)
    np.savez_compressed(out, labels=np.array(labels), meta=json.dumps(meta), member=member, nsamp=nsamp, rms=rms,
                        fingerprint=np.array(fp), fields=np.array(list(r.dtype.names)), **tab, **P)
    os.remove(path)
    return member, f"ok n={n} task={meta.get('task_type')}"

if __name__ == '__main__':
    M = json.load(open(f"{ROOT}/zip_members.json"))
    items = list(M)
    def key(x):  # run0 and session 1 first, then by session
        b = os.path.basename(x)
        s = 0 if b.endswith('_run0.mat') else int(b.split('_sess')[1][:2])
        return (s, x)
    items.sort(key=key)
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    with ProcessPoolExecutor(nw) as ex:
        for name, st in ex.map(process, items):
            print(name, st, flush=True)
