"""COG-BCI round 2 (PROTOCOL2012_SPEC): session-1 EEG spectra under the linked near-mastoid reference.

Per subject: download sub-XX.zip (whole file, curl; Zenodo 429s range requests), extract ONLY session-1
RS_Beg_EC + MATB{easy,med,diff} .set/.fdt, compute features, delete raw + zip.
Re-referencing is done on the continuous 0.5 Hz high-passed data (never on power):
  'mast' = (TP7+TP8)/2   (primary; TP9 does not exist -- electrode 10 was the ECG lead)
  'tp10' = TP10 alone     (exploratory single right mastoid)
  'car'  = average of good channels (exploratory, = round 1)
  'raw'  = recorded reference
Per recording npz: per 2-s epoch Welch PSD (1-s Hann, 50% overlap, 1-Hz bins 0-40 Hz) for each reference,
channel labels, bad-channel flags (round-1 rule: flat or robust z > 3 of broadband log variance).
Usage: python r2_cogbci_extract.py [nworkers]  (resumable)"""
import os, sys, json, shutil, warnings, numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.signal import welch, butter, sosfiltfilt
warnings.filterwarnings('ignore')
R2 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R1 = os.path.dirname(R2)
DATA, FEATS = f"{R2}/data", f"{R2}/feats"
URL = "https://zenodo.org/records/7413650/files/sub-{:02d}.zip?download=1"
FS = 500
SOS = butter(4, 0.5, 'highpass', fs=FS, output='sos')
NB = 41
SIZES = {f['key']: f['size'] for f in json.load(open(f"{R1}/rec.json"))['files']}
RECS = ['RS_Beg_EC', 'MATBeasy', 'MATBmed', 'MATBdiff']


def robz(x):
    m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)) + 1e-12
    return (x - m) / s


def features(setfile):
    import mne
    raw = mne.io.read_raw_eeglab(setfile, preload=True, verbose='error')
    labels = [c for c in raw.ch_names if not c.upper().startswith('ECG')]
    d = raw.get_data(picks=labels) * 1e6
    d = sosfiltfilt(SOS, d, axis=1)
    lp = np.log10(np.var(d, axis=1) + 1e-12)
    bad = (np.std(d, axis=1) < 0.1) | (np.abs(robz(lp)) > 3)
    L = {l: i for i, l in enumerate(labels)}
    refs = {'raw': d, 'car': d - d[~bad].mean(0, keepdims=True),
            'mast': d - 0.5 * (d[L['TP7']] + d[L['TP8']])[None],
            'tp10': d - d[L['TP10']][None]}
    ep = 2 * FS; n = d.shape[1] // ep
    out = dict(labels=np.array(labels), bad=bad, dur=raw.times[-1], n_epochs=n)
    for nm, x in refs.items():
        X = x[:, :n * ep].reshape(len(labels), n, ep).transpose(1, 0, 2)
        f, p = welch(X, fs=FS, nperseg=FS, noverlap=FS // 2, axis=-1)
        out['psd_' + nm] = p[:, :, :NB].astype(np.float32)
    return out


def process(sub):
    try:
        return _process(sub)
    except Exception as e:
        return sub, 'ERR ' + repr(e)


def _process(sub):
    import zipfile, subprocess, time
    tag = f"sub-{sub:02d}"
    flag = f"{FEATS}/{tag}.done"
    if os.path.exists(flag): return sub, 'cached'
    zp = f"{DATA}/{tag}.zip"; expected = SIZES[f"{tag}.zip"]
    for attempt in range(12):
        size = os.path.getsize(zp) if os.path.exists(zp) else 0
        if size == expected:
            try:
                with zipfile.ZipFile(zp) as zt:
                    zt.namelist()
                break
            except Exception:
                os.remove(zp); size = 0
        elif size > expected:
            os.remove(zp); size = 0
        cmd = ["curl", "-sSL", "--fail"] + (["-C", str(size)] if size > 0 else []) + ["-o", zp, URL.format(sub)]
        if subprocess.run(cmd).returncode != 0: time.sleep(60 * (1 + attempt))
    else:
        return sub, 'DOWNLOAD FAILED'
    log = []
    with zipfile.ZipFile(zp) as z:
        names = z.namelist()
        sn = [n for n in names if "/ses-S1/eeg/" in n]
        for rec in RECS:
            out = f"{FEATS}/{tag}_ses-S1_{rec}.npz"
            if os.path.exists(out): continue
            cand = [n for n in sn if os.path.basename(n).lower() == rec.lower() + '.set']
            if not cand: log.append(f"missing {rec}"); continue
            setn = cand[0]; fdtn = [n for n in names if n.lower() == setn[:-4].lower() + '.fdt']
            for m in [setn] + fdtn:
                z.extract(m, DATA)
            try:
                np.savez_compressed(out, **features(f"{DATA}/{setn}"))
            except Exception as e:
                log.append(f"fail {rec} {e!r}")
            finally:
                for m in [setn] + fdtn:
                    if os.path.exists(f"{DATA}/{m}"): os.remove(f"{DATA}/{m}")
    open(flag, 'w').write('\n'.join(log))
    os.remove(zp)
    shutil.rmtree(f"{DATA}/{tag}", ignore_errors=True)
    return sub, 'ok ' + '; '.join(log)


if __name__ == '__main__':
    os.makedirs(FEATS, exist_ok=True); os.makedirs(DATA, exist_ok=True)
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    with ProcessPoolExecutor(nw) as ex:
        for s, st in ex.map(process, range(1, 30)):
            print(s, st, flush=True)
