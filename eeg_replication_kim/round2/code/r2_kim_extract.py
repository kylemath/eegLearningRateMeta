"""Round 2 (PROTOCOL2012_SPEC.md) streamed feature extraction, Kim et al. 2022 (figshare 21644429).
Needed files: Sxx_RestingState.mat (primary EEG source, eyes-open rest at the start of session 1) and Sxx_Session1.mat
(session-1 ITI, secondary source). Session-2 behaviour is reused from round 1 (results/run_pvc.csv), so Session2 files
are NOT downloaded.

Reference: M1/M2 are NOT in the files (verified: every file has 62 channels; README says M1, M2, VEO, HEO, EKG, EMG
"were not used for recording"). Per PROTOCOL2012_SPEC the nearest near-mastoid pair is used: linked TP7/TP8,
ref = (TP7 + TP8) / 2, applied to the continuous (rest) or per-trial (ITI) time series BEFORE spectra are computed.
CAR (all channels except CB1/CB2, identical to round 1) and the recorded (raw) reference are stored as well.

Processing identical to round 1 otherwise: 0.5 Hz 4th-order zero-phase Butterworth high-pass (continuous for rest,
whole trial for ITI), rest cut into non-overlapping 2 s epochs, ITI = samples 0..2000; Welch 1 s Hann, 50 % overlap,
1 Hz bins 0..40 Hz.  download -> extract -> save npz in round2/feats -> delete raw .mat.
Usage: python r2_kim_extract.py [nworkers]   (resumable)"""
import json, os, re, subprocess, sys, numpy as np, scipy.io as sio
from scipy.signal import welch, butter, sosfiltfilt
from concurrent.futures import ProcessPoolExecutor

R2 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R1 = os.path.dirname(R2)
DATA, FEATS = f"{R2}/data", f"{R2}/feats"
os.makedirs(DATA, exist_ok=True); os.makedirs(FEATS, exist_ok=True)
SOS = butter(4, 0.5, 'highpass', fs=1000, output='sos')
NB = 41
LOC = [l.split()[3].rstrip('.').upper() for l in open(f"{R1}/68channelBCI.loc") if l.strip()]
LABELS = [c for c in LOC if c not in ('M1', 'M2', 'VEO', 'HEO', 'EKG', 'EMG')]
assert len(LABELS) == 62
CAR_OK = np.array([l not in ('CB1', 'CB2') for l in LABELS])
I_TP7, I_TP8 = LABELS.index('TP7'), LABELS.index('TP8')


def psd(x):
    f, p = welch(x, fs=1000, nperseg=1000, noverlap=500, axis=-1)
    return p[:, :NB].astype(np.float32)


def refs(d):
    return {'raw': d,
            'mast': d - 0.5 * (d[I_TP7] + d[I_TP8])[None],
            'car': d - d[CAR_OK].mean(0, keepdims=True)}


def download(name, fid):
    path = f"{DATA}/{name}"
    for attempt in range(6):
        if os.path.exists(path) and os.path.getsize(path) > 1e6:
            try:
                return path, sio.loadmat(path, squeeze_me=True, struct_as_record=False)
            except Exception:
                os.remove(path)
        subprocess.run(["curl", "-sL", "--retry", "5", "-C", "-", "-o", path,
                        f"https://ndownloader.figshare.com/files/{fid}"])
    return path, None


def process(item):
    try:
        return _process(item)
    except Exception as e:
        return item[0], 'ERR ' + repr(e)


def _process(item):
    name, fid, size = item
    out = f"{FEATS}/{name[:-4]}.npz"
    if os.path.exists(out): return name, 'cached'
    path, m = download(name, fid)
    if m is None: return name, 'FAILED'
    if 'RestingState' in name:
        E = m['EEG']; d = np.asarray(E.data, float)
        assert d.shape[0] == 62 and int(E.srate) == 1000, d.shape
        R = refs(sosfiltfilt(SOS, d, axis=1))
        ne = d.shape[1] // 2000
        P = {f'rest_{k}': np.stack([psd(v[:, i * 2000:(i + 1) * 2000]) for i in range(ne)]) for k, v in R.items()}
        np.savez_compressed(out, labels=np.array(LABELS), n_samples=d.shape[1], n_chan_file=d.shape[0], **P)
    else:
        B = m['BCI']; n = len(B.data); assert int(B.srate) == 1000
        P = {f'iti_{k}': np.full((n, 62, NB), np.nan, np.float32) for k in ('raw', 'mast', 'car')}
        for i in range(n):
            d = np.asarray(B.data[i], float); assert d.shape[0] == 62
            if d.shape[1] < 4000: continue
            for k, v in refs(sosfiltfilt(SOS, d, axis=1)).items():
                P[f'iti_{k}'][i] = psd(v[:, :2000])
        td = np.atleast_1d(B.TrialData)
        pp = np.array([str(getattr(t, 'prePostIntervention')) for t in td])
        np.savez_compressed(out, labels=np.array(LABELS), prepost=pp, **P)
    os.remove(path)
    return name, 'ok'


if __name__ == '__main__':
    art = json.load(open(f"{R1}/art.json"))
    items = [(f['name'], f['id'], f['size']) for f in art['files'] if re.search(r'_(RestingState|Session1)\.mat$', f['name'])]
    items.sort(key=lambda x: (0 if 'Rest' in x[0] else 1, x[0]))
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    with ProcessPoolExecutor(nw) as ex:
        for name, st in ex.map(process, items):
            print(name, st, flush=True)
