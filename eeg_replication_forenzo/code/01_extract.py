"""Forenzo et al. 2023 (KiltHub/figshare article 23677098): stream each subject zip -> per-run features -> delete raw.
Adapted from eeg_replication_stieger/code/01_extract.py (same lab, same BCI2000 cursor pipeline, same spectral definitions).

Per run (.mat v7.3, struct `eeg`; data 68 x samples @1000 Hz, 64 labelled ch + 4 unlabelled aux ch):
  * channels: the 64 labelled channels minus M1/M2 -> the identical 62-channel Neuroscan set used in Stieger 2021.
  * 0.5 Hz high-pass (4th-order zero-phase Butterworth, as Stieger) applied to the continuous run (DC offsets are ~1e5 uV).
  * event.latency = cursor/feedback onset (verified with HEOG: saccades to OSA targets start ~1.7 s before latency,
    i.e. target onset = latency - 2000 ms, as the paper's 2 s target phase). Windows per trial (samples rel. latency):
      iti  = [-3000, -2000)  1 s blank-screen inter-trial interval before the target cue (PRIMARY 'pre-cue ITI')
      pre2 = [-4000, -2000)  2 s pre-cue (previous trial's 1 s frozen post-feedback + 1 s blank ITI; Stieger-length window)
      tgt  = [-2000, 0)      2 s target/cue window before feedback
  * Welch PSD: 1 s Hann windows, 50 % overlap, 1 Hz bins 0..40 Hz (identical to Stieger psd()).
  * Common-average reference over good channels excluding CB1/CB2 (as Stieger). The dataset has no noisy-channel flag,
    so per-run noisy channels (robust z of log broadband variance > 3, or flat) are excluded from the CAR (stored as noisechan).
Usage: python 01_extract.py [nworkers]   (resumable; one feats/SubjectXX.npz per subject)"""
import json, os, subprocess, sys, zipfile, numpy as np, h5py
from scipy.signal import welch, butter, sosfiltfilt
from concurrent.futures import ProcessPoolExecutor
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA, FEATS = f"{ROOT}/data", f"{ROOT}/feats"
os.makedirs(DATA, exist_ok=True); os.makedirs(FEATS, exist_ok=True)
SOS = butter(4, 0.5, 'highpass', fs=1000, output='sos')
NB = 41
WIN = {'iti': (-3000, -2000), 'pre2': (-4000, -2000), 'tgt': (-2000, 0)}

def psd(x):  # ch x n -> ch x NB  (identical to Stieger)
    f, p = welch(x, fs=1000, nperseg=1000, noverlap=500, axis=-1)
    return p[:, :NB].astype(np.float32)

def h5str(f, ds):
    return ''.join(chr(c) for c in np.asarray(ds).ravel())

def read_run(path):
    with h5py.File(path, 'r') as f:
        e = f['eeg']
        labels = [h5str(f, f[r]) for r in np.asarray(e['labels']).ravel()]
        X = np.asarray(e['data'], dtype=np.float64).T          # 68 x samples
        ev = e['event']
        lat = np.array([float(np.asarray(f[r]).ravel()[0]) for r in np.asarray(ev['latency']).ravel()])
        dur = np.array([float(np.asarray(f[r]).ravel()[0]) for r in np.asarray(ev['duration']).ravel()])
        info = dict(axis=h5str(f, e['axis']), task=h5str(f, e['task']), session=h5str(f, e['session']),
                    run=h5str(f, e['run']), subject=h5str(f, e['subject']), fs=float(np.asarray(e['fs']).ravel()[0]))
        beh = dict(outcome=np.asarray(e['outcome'], float).ravel(), targets=np.asarray(e['targets'], float).ravel(),
                   results=np.asarray(e['results'], float).ravel(), latency=lat, duration=dur)
    return labels, X, info, beh

def run_features(labels, X):
    lab64 = labels[:64]
    keep = [i for i, l in enumerate(lab64) if l not in ('M1', 'M2')]
    lab = [lab64[i] for i in keep]
    d = X[keep]; d = d - d.mean(1, keepdims=True)
    d = sosfiltfilt(SOS, d, axis=1)
    lv = np.log10(d.var(1) + 1e-12)
    med = np.median(lv); mad = 1.4826 * np.median(np.abs(lv - med))
    z = (lv - med) / (mad if mad > 0 else 1)
    noisy = (z > 3) | (z < -6) | (d.var(1) < 1e-6)
    good = np.array([l not in ('CB1', 'CB2') for l in lab]) & ~noisy
    dc = d - d[good].mean(0, keepdims=True)
    return lab, d, dc, np.where(noisy)[0] + 1   # noisechan 1-based like Stieger

def process_run(path):
    labels, X, info, beh = read_run(path)
    lab, d, dc, nz = run_features(labels, X)
    n = len(beh['latency']); T = d.shape[1]
    P = {k: np.full((n, 62, NB), np.nan, np.float32) for k in ('iti_raw', 'iti_car', 'pre2_car', 'tgt_car')}
    rms = np.full((n, 62), np.nan, np.float32); ptp = np.full((n, 62), np.nan, np.float32)
    for i, L in enumerate(beh['latency']):
        L = int(round(L)) - 1   # MATLAB 1-based sample index -> 0-based
        for w, (a, b) in WIN.items():
            if L + a < 0 or L + b > T: continue
            sl = slice(L + a, L + b)
            if w == 'iti':
                P['iti_raw'][i] = psd(d[:, sl]); P['iti_car'][i] = psd(dc[:, sl])
                rms[i] = dc[:, sl].std(1); ptp[i] = np.ptp(dc[:, sl], axis=1)
            else:
                P[f'{w}_car'][i] = psd(dc[:, sl])
    return lab, info, beh, nz, P, rms, ptp, T

def process(item):
    try: return _process(item)
    except Exception as e:
        import traceback; return item[0], 'ERR ' + repr(e) + traceback.format_exc()[-500:]

def _process(item):
    name, fid, size = item
    subj = name[:-4]
    out = f"{FEATS}/{subj}.npz"
    if os.path.exists(out): return name, 'cached'
    zpath = f"{DATA}/{name}"
    for attempt in range(8):
        if os.path.exists(zpath) and os.path.getsize(zpath) == size:
            try:
                with zipfile.ZipFile(zpath) as zf: zf.infolist(); break
            except Exception: os.remove(zpath)
        if os.path.exists(zpath) and os.path.getsize(zpath) > size: os.remove(zpath)
        subprocess.run(["curl", "-sL", "--retry", "10", "--retry-delay", "5", "-C", "-", "-o", zpath,
                        f"https://ndownloader.figshare.com/files/{fid}"])
    else:
        return name, 'FAILED download'
    runs = []
    tmp = f"{DATA}/{subj}_tmp.mat"
    with zipfile.ZipFile(zpath) as zf:
        members = [m for m in zf.infolist() if m.filename.endswith('.mat')]
        zinfo = [(m.filename, m.date_time) for m in members]
        for m in members:
            with zf.open(m) as src, open(tmp, 'wb') as dst:
                while True:
                    b = src.read(1 << 24)
                    if not b: break
                    dst.write(b)
            lab, info, beh, nz, P, rms, ptp, T = process_run(tmp)
            info['file'] = os.path.basename(m.filename); info['zip_datetime'] = list(m.date_time); info['n_samples'] = T
            runs.append((info, beh, nz, P, rms, ptp))
            os.remove(tmp)
    R = len(runs)
    ntr = max(len(r[1]['outcome']) for r in runs)
    def stack(get, shape_tail, dtype=np.float32):
        A = np.full((R, ntr) + shape_tail, np.nan, dtype)
        for k, r in enumerate(runs):
            v = get(r); A[k, :len(v)] = v
        return A
    save = dict(labels=np.array(lab), runinfo=json.dumps([r[0] for r in runs]),
                noisechan=json.dumps([r[2].tolist() for r in runs]), zinfo=json.dumps(zinfo))
    for k in ('outcome', 'targets', 'results', 'latency', 'duration'):
        save[f'tab_{k}'] = stack(lambda r: r[1][k], (), np.float64)
    for k in ('iti_raw', 'iti_car', 'pre2_car', 'tgt_car'):
        save[k] = stack(lambda r: r[3][k], (62, NB))
    save['rms'] = stack(lambda r: r[4], (62,)); save['ptp'] = stack(lambda r: r[5], (62,))
    np.savez_compressed(out, **save)
    os.remove(zpath)
    return name, f'ok {R} runs'

if __name__ == '__main__':
    art = json.load(open(f"{ROOT}/art.json"))
    items = [(f['name'], f['id'], f['size']) for f in art['files'] if f['name'].endswith('.zip')]
    if len(sys.argv) > 2: items = [it for it in items if it[0] in sys.argv[2].split(',')]
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    with ProcessPoolExecutor(nw) as ex:
        for name, st in ex.map(process, items):
            print(name, st, flush=True)
