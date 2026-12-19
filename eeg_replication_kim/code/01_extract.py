"""Streamed feature extraction for Kim et al. 2022 (figshare 21644429).
For each needed file (Sxx_RestingState.mat, Sxx_Session1.mat, Sxx_Session2.mat; Intervention files are NOT needed and
not downloaded): download -> extract features -> save small npz in feats/ -> delete raw .mat.

Session files: per-trial Welch PSDs computed EXACTLY as in the Stieger pipeline
(eeg_replication_stieger/code/01_extract.py): whole trial 0.5 Hz 4th-order zero-phase Butterworth high-pass,
common-average reference over all channels except CB1/CB2 (Kim has no dataset-flagged noise channels),
ITI window = samples 0..2000 (2 s pre-cue), target window = 2000..4000; Welch 1 s Hann, 50% overlap -> 1 Hz bins 0..40 Hz.
Both raw (recorded) reference and CAR are stored.
Resting state: continuous ~5 min eyes-open recording; 0.5 Hz high-pass on the continuous signal, the same CAR, then cut
into consecutive non-overlapping 2 s epochs, each processed with the identical Welch settings (so that rest and ITI
features are directly comparable: epochs x ch x 41).
Usage: python 01_extract.py [nworkers]   (resumable: skips files whose npz exists)"""
import json, os, re, subprocess, sys, numpy as np, scipy.io as sio
from scipy.signal import welch, butter, sosfiltfilt
from concurrent.futures import ProcessPoolExecutor
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA, FEATS = f"{ROOT}/data", f"{ROOT}/feats"
os.makedirs(DATA, exist_ok=True); os.makedirs(FEATS, exist_ok=True)
SOS = butter(4, 0.5, 'highpass', fs=1000, output='sos')
NB = 41
# 62 recorded channels = 68channelBCI.loc minus M1, M2, VEO, HEO, EKG, EMG (README)
LOC = [l.split()[3].rstrip('.').upper() for l in open(f"{ROOT}/68channelBCI.loc") if l.strip()]
LABELS = [c for c in LOC if c not in ('M1', 'M2', 'VEO', 'HEO', 'EKG', 'EMG')]
assert len(LABELS) == 62
REF_OK = np.array([l not in ('CB1', 'CB2') for l in LABELS])


def psd(x):  # ch x n -> ch x NB  (identical to Stieger)
    f, p = welch(x, fs=1000, nperseg=1000, noverlap=500, axis=-1)
    return p[:, :NB].astype(np.float32)


def car(d): return d - d[REF_OK].mean(0, keepdims=True)


def mcos_str(x):
    """MATLAB string objects (MCOS) are unreadable by scipy; return None (group taken from IntervalData.xlsx)."""
    if isinstance(x, (str, int, float, np.integer, np.floating)): return x
    return None


def download(name, fid):
    path = f"{DATA}/{name}"
    for attempt in range(6):
        if os.path.exists(path) and os.path.getsize(path) > 1e6:
            try:
                return path, sio.loadmat(path, squeeze_me=True, struct_as_record=False)
            except Exception:
                os.remove(path)
        subprocess.run(["curl", "-sL", "--retry", "5", "-C", "-", "-o", path, f"https://ndownloader.figshare.com/files/{fid}"])
    return path, None


def process(item):
    try: return _process(item)
    except Exception as e: return item[0], 'ERR ' + repr(e)


def _process(item):
    name, fid, size = item
    out = f"{FEATS}/{name[:-4]}.npz"
    if os.path.exists(out): return name, 'cached'
    path, m = download(name, fid)
    if m is None: return name, 'FAILED'
    if 'RestingState' in name:
        E = m['EEG']; d = np.asarray(E.data, float); assert d.shape[0] == 62 and int(E.srate) == 1000
        d = sosfiltfilt(SOS, d, axis=1); dc = car(d)
        ne = d.shape[1] // 2000
        P = {k: np.full((ne, 62, NB), np.nan, np.float32) for k in ('rest_raw', 'rest_car')}
        rms = np.zeros((ne, 62), np.float32)
        for i in range(ne):
            sl = slice(i * 2000, (i + 1) * 2000)
            P['rest_raw'][i] = psd(d[:, sl]); P['rest_car'][i] = psd(dc[:, sl]); rms[i] = d[:, sl].std(1)
        md = {k: mcos_str(getattr(E.metadata, k)) for k in E.metadata._fieldnames}
        np.savez_compressed(out, labels=np.array(LABELS), meta=json.dumps(md, default=str), n_samples=d.shape[1], rms=rms, **P)
    else:
        B = m['BCI']; n = len(B.data); assert int(B.srate) == 1000
        P = {k: np.full((n, 62, NB), np.nan, np.float32) for k in ('iti_raw', 'iti_car', 'tgt_raw', 'tgt_car')}
        rms = np.full((n, 62), np.nan, np.float32); lens = np.zeros(n, int)
        for i in range(n):
            d = np.asarray(B.data[i], float); lens[i] = d.shape[1]
            assert d.shape[0] == 62
            if d.shape[1] < 4000: continue
            d = sosfiltfilt(SOS, d, axis=1); dc = car(d)
            for w, sl in (('iti', slice(0, 2000)), ('tgt', slice(2000, 4000))):
                P[w + '_raw'][i] = psd(d[:, sl]); P[w + '_car'][i] = psd(dc[:, sl])
            rms[i] = d[:, :2000].std(1)
        td = np.atleast_1d(B.TrialData)
        tab = {k: np.array([getattr(t, k) for t in td]) for k in td[0]._fieldnames}
        md = {k: mcos_str(getattr(B.metadata, k)) for k in B.metadata._fieldnames}
        np.savez_compressed(out, labels=np.array(LABELS), meta=json.dumps(md, default=str), rms=rms, lens=lens,
                            **{f"tab_{k}": v for k, v in tab.items()}, **P)
    os.remove(path)
    return name, 'ok'


if __name__ == '__main__':
    art = json.load(open(f"{ROOT}/art.json"))
    items = [(f['name'], f['id'], f['size']) for f in art['files'] if re.search(r'_(RestingState|Session\d)\.mat$', f['name'])]
    order = {'RestingState': 0, 'Session1': 1, 'Session2': 2}
    items.sort(key=lambda x: (order[x[0][4:-4]], x[0]))
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    with ProcessPoolExecutor(nw) as ex:
        for name, st in ex.map(process, items):
            print(name, st, flush=True)
