"""Download each session .mat from figshare (article 13123148), extract trial table + per-trial Welch PSDs
(ITI window and target/pre-feedback window; raw-reference and common-average-reference), save small npz, delete raw .mat.
Usage: python 01_extract.py [nworkers]  (resumable)"""
import json, os, subprocess, sys, numpy as np, scipy.io as sio
from scipy.signal import welch, butter, sosfiltfilt
from concurrent.futures import ProcessPoolExecutor
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA, FEATS = f"{ROOT}/data", f"{ROOT}/feats"
SOS = butter(4, 0.5, 'highpass', fs=1000, output='sos')
NB = 41  # bins 0..40 Hz at 1 Hz resolution

def psd(x):  # x: ch x 2000 -> ch x NB
    f, p = welch(x, fs=1000, nperseg=1000, noverlap=500, axis=-1)
    return p[:, :NB].astype(np.float32)

def process(item):
    try: return _process(item)
    except Exception as e: return item[0], 'ERR '+repr(e)

def _process(item):
    name, fid = item
    out = f"{FEATS}/{name[:-4]}.npz"
    if os.path.exists(out): return name, 'cached'
    path = f"{DATA}/{name}"
    for attempt in range(5):
        if os.path.exists(path) and os.path.getsize(path) > 1e6:
            try:
                m = sio.loadmat(path, squeeze_me=True, struct_as_record=False); break
            except Exception as e:
                os.remove(path)
        subprocess.run(["curl", "-sL", "--retry", "5", "-C", "-", "-o", path, f"https://ndownloader.figshare.com/files/{fid}"])
    else:
        return name, 'FAILED'
    B = m['BCI']; n = len(B.data)
    labels = [str(x) for x in B.chaninfo.label]
    ref_ok = np.array([l not in ('CB1', 'CB2') for l in labels])
    nz = np.atleast_1d(B.chaninfo.noisechan).astype(int)
    P = {k: np.full((n, 62, NB), np.nan, np.float32) for k in ('iti_raw', 'iti_car', 'tgt_raw', 'tgt_car')}
    rms = np.full((n, 62), np.nan, np.float32)
    for i in range(n):
        d = np.asarray(B.data[i], float)
        if d.shape[1] < 4000: continue
        d = sosfiltfilt(SOS, d, axis=1)
        good = ref_ok.copy()
        for z in nz:
            if 1 <= z <= 62: good[z - 1] = False
        dc = d - d[good].mean(0, keepdims=True)
        for w, sl in (('iti', slice(0, 2000)), ('tgt', slice(2000, 4000))):
            P[w + '_raw'][i] = psd(d[:, sl]); P[w + '_car'][i] = psd(dc[:, sl])
        rms[i] = d[:, :2000].std(1)
    td = B.TrialData
    tab = {k: np.array([getattr(t, k) for t in td], float) for k in td[0]._fieldnames}
    md = {k: (getattr(B.metadata, k) if not isinstance(getattr(B.metadata, k), np.ndarray) else None) for k in B.metadata._fieldnames}
    np.savez_compressed(out, labels=np.array(labels), noisechan=nz, meta=json.dumps(md, default=str),
                        rms=rms, **{f"tab_{k}": v for k, v in tab.items()}, **P)
    os.remove(path)
    return name, 'ok'

if __name__ == '__main__':
    art = json.load(open(f"{ROOT}/art.json"))
    items = [(f['name'], f['id']) for f in art['files'] if f['name'].endswith('.mat')]
    # session 1 for all subjects first, then the rest in order
    items.sort(key=lambda x: (int(x[0].split('_')[-1][:-4]) != 1, int(x[0].split('_')[0][1:]), int(x[0].split('_')[-1][:-4])))
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    with ProcessPoolExecutor(nw) as ex:
        for name, st in ex.map(process, items):
            print(name, st, flush=True)
