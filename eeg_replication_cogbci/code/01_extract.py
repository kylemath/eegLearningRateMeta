"""COG-BCI (Hinss et al. 2023; Zenodo 7413650 v4) feature extraction.

For each subject, downloads sub-XX.zip (~1.1 GB; curl, resumable), extracts ONLY the needed members, then deletes
the zip (streamed: download -> features -> delete). (A first attempt used HTTP range requests via remotezip, but
Zenodo answered with HTTP 429 rate limiting, so whole-zip download with one request per subject is used.)
  - behavioral/MATB_{Easy,Med,Diff}.mat for sessions 1-3  -> kept (tiny) in feats/behav/
  - eeg/RS_{Beg,End}_{EC,EO}.set/.fdt for sessions 1-3     -> PSD features, raw deleted
  - eeg/MATB{easy,med,diff}.set/.fdt for session 1 only     -> PSD features, raw deleted
Features per recording (npz in feats/): per 2-s epoch Welch PSD (1 s Hann, 50% overlap, 1 Hz bins, 0-40 Hz),
for the common-average reference ('car') and the recorded reference ('raw'), after 0.5 Hz zero-phase high-pass.
Bad channels (flat, or robust z > 3 of median broadband log power) are flagged and excluded from the CAR.
Usage: python 01_extract.py [nworkers]   (resumable)"""
import os, sys, json, shutil, warnings, numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.signal import welch, butter, sosfiltfilt
warnings.filterwarnings('ignore')
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA, FEATS = f"{ROOT}/data", f"{ROOT}/feats"
URL = "https://zenodo.org/records/7413650/files/sub-{:02d}.zip?download=1"
FS = 500
SOS = butter(4, 0.5, 'highpass', fs=FS, output='sos')
NB = 41
SIZES = {f['key']: f['size'] for f in json.load(open(f"{ROOT}/rec.json"))['files']}
RS = ['RS_Beg_EC', 'RS_Beg_EO', 'RS_End_EC', 'RS_End_EO']
MATB = ['MATBeasy', 'MATBmed', 'MATBdiff']


def robz(x):
    m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)) + 1e-12
    return (x - m) / s


def features(setfile):
    import mne
    raw = mne.io.read_raw_eeglab(setfile, preload=True, verbose='error')
    labels = [c for c in raw.ch_names if not c.upper().startswith('ECG')]
    d = raw.get_data(picks=labels) * 1e6                                  # uV, ch x time
    d = sosfiltfilt(SOS, d, axis=1)
    lp = np.log10(np.var(d, axis=1) + 1e-12)
    bad = (np.std(d, axis=1) < 0.1) | (np.abs(robz(lp)) > 3)
    car = d - d[~bad].mean(0, keepdims=True)
    ep = 2 * FS
    n = d.shape[1] // ep
    out = {}
    for nm, x in (('raw', d), ('car', car)):
        X = x[:, :n * ep].reshape(len(labels), n, ep).transpose(1, 0, 2)  # epochs x ch x samples
        f, p = welch(X, fs=FS, nperseg=FS, noverlap=FS // 2, axis=-1)
        out[nm] = p[:, :, :NB].astype(np.float32)
        out[nm + '_ptp'] = np.ptp(X, axis=-1).astype(np.float32)
    ann = [(float(o), str(s)) for o, s in zip(raw.annotations.onset, raw.annotations.description)]
    return dict(labels=np.array(labels), bad=bad, dur=raw.times[-1], n_epochs=n,
                psd_car=out['car'], psd_raw=out['raw'], ptp_car=out['car_ptp'], n_annot=len(ann),
                annot_head=json.dumps(ann[:5] + ann[-5:]))


def process(sub):
    try:
        return _process(sub)
    except Exception as e:
        return sub, 'ERR ' + repr(e)


def _process(sub):
    import zipfile, subprocess, time
    os.makedirs(f"{FEATS}/behav", exist_ok=True)
    tag = f"sub-{sub:02d}"
    done_flag = f"{FEATS}/{tag}.done"
    if os.path.exists(done_flag):
        return sub, 'cached'
    log = []
    zp = f"{DATA}/{tag}.zip"
    expected = SIZES[f"{tag}.zip"]
    for attempt in range(10):
        size = os.path.getsize(zp) if os.path.exists(zp) else 0
        if size == expected:
            try:
                with zipfile.ZipFile(zp) as zt:
                    if zt.testzip() is None: break
            except Exception:
                pass
            os.remove(zp); size = 0
        elif size > expected:
            os.remove(zp); size = 0
        cmd = ["curl", "-sSL", "--fail"] + (["-C", str(size)] if size > 0 else []) + ["-o", zp, URL.format(sub)]
        r = subprocess.run(cmd)
        if r.returncode != 0: time.sleep(60 * (1 + attempt))
    else:
        return sub, 'DOWNLOAD FAILED'
    with zipfile.ZipFile(zp) as z:
        names = z.namelist()
        for ses in (1, 2, 3):
            pre = f"ses-S{ses}/"   # zips are either sub-XX/ses-SY/... or sub-XX/sub-XX/ses-SY/...
            sn = [n for n in names if f"/{pre}" in n]
            for n in sn:
                if f"/{pre}behavioral/MATB" in n and n.endswith('.mat'):
                    dst = f"{FEATS}/behav/{tag}_ses-S{ses}_{os.path.basename(n)}"
                    if not os.path.exists(dst):
                        z.extract(n, DATA); shutil.move(f"{DATA}/{n}", dst)
            want = RS + (MATB if ses == 1 else [])
            for rec in want:
                out = f"{FEATS}/{tag}_ses-S{ses}_{rec}.npz"
                if os.path.exists(out):
                    continue
                # file names vary in case (e.g. RS_End_Ec)
                cand = [n for n in sn if f"/{pre}eeg/" in n and os.path.basename(n).lower() == rec.lower() + '.set']
                if not cand:
                    log.append(f"missing {tag} {pre}{rec}"); continue
                setn = cand[0]; fdtn = [n for n in names if n.lower() == setn[:-4].lower() + '.fdt']
                z.extract(setn, DATA)
                for f in fdtn: z.extract(f, DATA)
                try:
                    F = features(f"{DATA}/{setn}")
                    np.savez_compressed(out, **F)
                except Exception as e:
                    log.append(f"fail {setn} {e!r}")
                finally:
                    for f in [setn] + fdtn:
                        if os.path.exists(f"{DATA}/{f}"): os.remove(f"{DATA}/{f}")
    open(done_flag, 'w').write('\n'.join(log))
    os.remove(zp)
    return sub, 'ok ' + '; '.join(log)


if __name__ == '__main__':
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    subs = list(range(1, 30))
    with ProcessPoolExecutor(nw) as ex:
        for s, st in ex.map(process, subs):
            print(s, st, flush=True)
