"""Per-EDF spectral feature extraction (PREREG.md + Amendment 1). One npz per EDF in feats/<ds>/.
Pipeline: drop EOG -> 0.5 Hz HP (4th-order zero-phase Butterworth) -> channel QC:
  resolved = SD > 5 x quantisation step; good = resolved & |log10(SD / median SD of resolved)| < 0.7
-> add reference channel (CPz for FLS, Cz for RAS) as zeros (treated as good) -> average reference over good channels
-> 2 s non-overlapping epochs, Welch (1 s Hann, 50% overlap, 1 Hz bins, 0..45 Hz)
-> reject epochs with |robust z| > 3 of mean log 1-40 Hz power (good channels).
Saves epoch PSDs (ep x ch x 46), labels, good mask, SDs, quantisation steps, header date/time, duration, HF ratio.
Usage: python 01_extract.py [fls|ras] [nworkers]"""
import os, sys, glob, numpy as np, mne
from scipy.signal import welch, butter, sosfiltfilt
from concurrent.futures import ProcessPoolExecutor
mne.set_log_level('ERROR')
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FS, NB = 500, 46

def robz(x):
    m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)); return (x - m) / (s if s > 0 else 1)

def clean_name(c, ref):
    c = c[3:] if c.startswith('EEG') else c
    return c[:-len(ref)] if c.endswith(ref) else c

def header_dt(path):
    h = open(path, 'rb').read(256).decode('latin1')
    return h[168:176], h[176:184]

def qstep(x):
    u = np.unique(x); d = np.diff(u); d = d[d > 0]
    return d.min() if len(d) else 0.0

def process(args):
    path, out, ref = args
    if os.path.exists(out): return os.path.basename(path), 'cached'
    try:
        raw = mne.io.read_raw_edf(path, preload=True)
        names = raw.ch_names
        eeg = [c for c in names if 'EOG' not in c.upper() and 'ANNOT' not in c.upper()]
        X = raw.get_data(picks=eeg) * 1e6  # 'uV' assuming the header's mV label
        labs = [clean_name(c, ref) for c in eeg]
        steps = np.array([qstep(x) for x in X])
        sos = butter(4, 0.5, 'highpass', fs=FS, output='sos')
        X = sosfiltfilt(sos, X, axis=1)
        sd = X[:, FS * 2:-FS * 2].std(1) if X.shape[1] > FS * 8 else X.std(1)
        resolved = (sd > 0) & (sd > 5 * steps)
        med = np.median(sd[resolved]) if resolved.any() else np.nan
        good = resolved & (np.abs(np.log10(np.where(sd > 0, sd, 1e-30) / med)) < 0.7) if resolved.any() else resolved
        if ref not in labs:
            X = np.vstack([X, np.zeros((1, X.shape[1]))]); labs.append(ref)
            good = np.append(good, good.sum() > 0); resolved = np.append(resolved, True)
            sd = np.append(sd, 0.0); steps = np.append(steps, 0.0)
        if good.sum() < 2:
            np.savez_compressed(out, psd=np.zeros((0, len(labs), NB), np.float32), labels=np.array(labs), good=good,
                                resolved=resolved, sd=sd, steps=steps, ep_ok=np.zeros(0, bool), hdr_date=header_dt(path)[0],
                                hdr_time=header_dt(path)[1], dur=raw.times[-1] + 1 / FS, hf=np.nan, nchan_file=len(names))
            return os.path.basename(path), 'NO GOOD CHANNELS'
        Xc = X - X[good].mean(0, keepdims=True)
        nep = Xc.shape[1] // (2 * FS)
        E = Xc[:, :nep * 2 * FS].reshape(len(labs), nep, 2 * FS).transpose(1, 0, 2)
        f, Pe = welch(E, fs=FS, nperseg=FS, noverlap=FS // 2, axis=-1)
        hfr = np.log10(np.median(Pe[:, good][:, :, 60:81].mean(-1).mean(0) / Pe[:, good][:, :, 1:41].mean(-1).mean(0)))
        Pe = Pe[:, :, :NB].astype(np.float32)
        lb = np.log10(Pe[:, good, 1:41].mean(-1) + 1e-30).mean(1)
        ep_ok = np.abs(robz(lb)) < 3
        d, t = header_dt(path)
        np.savez_compressed(out, psd=Pe, labels=np.array(labs), good=good, resolved=resolved, sd=sd, steps=steps,
                            ep_ok=ep_ok, hdr_date=d, hdr_time=t, dur=raw.times[-1] + 1 / FS, hf=hfr, nchan_file=len(names))
        return os.path.basename(path), f'ok nep={nep} good_ep={ep_ok.sum()} good_ch={good.sum()} medsd={med:.1f} hf={hfr:.2f}'
    except Exception as e:
        return os.path.basename(path), 'ERR ' + repr(e)

if __name__ == '__main__':
    ds = sys.argv[1] if len(sys.argv) > 1 else 'fls'
    nw = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    if ds == 'fls':
        files, ref, od = sorted(glob.glob(f"{ROOT}/data/EEG_FLS/*.edf")), 'CPz', f"{ROOT}/feats/fls"
    else:
        files, ref, od = sorted(glob.glob(f"{ROOT}/data/ras/EEG/*.edf")), 'CPz', f"{ROOT}/feats/ras_cpz"  # labels say CPz-referenced (web page says Cz)
    os.makedirs(od, exist_ok=True)
    items = [(p, f"{od}/{os.path.basename(p)[:-4]}.npz", ref) for p in files]
    with ProcessPoolExecutor(nw) as ex:
        for n, s in ex.map(process, items):
            print(n, s, flush=True)
