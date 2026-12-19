"""Round 2 (2012 protocol) extraction for EEG-VML (Zenodo 1434949).
Re-downloads each S<k>.mat by HTTP range request (reusing round-1 zip index + fetch()), computes spectra under
LINKED MASTOIDS = x - (TP9 + TP10)/2 (data recorded vs TPP9h, which is the implicit zero channel) and under CAR,
re-referencing the continuous (0.5 Hz high-passed) time series BEFORE Welch. Deletes the raw .mat afterwards.

Saved per subject to round2/feats/S<k>.npz:
  pre_lm, pre_car, post_lm, post_car : ch x 91 (0-45 Hz, 0.5 Hz) mean Welch PSD over clean 2-s windows (round-1 window rule,
                                       one mask per recording applied to both references)
  tb_lm, tb_car : 50 x ch x 91 block-1 trial-baseline PSDs (2-s Hann, 1-s step), NaN for missing trials
  bad : round-1 bad-channel mask (loaded from round-1 feats for identity), ref_pair : channels used for mastoid reference
Usage: python r2_reaching_extract.py [nworkers] [S1,S2,...]
"""
import os, sys, json, numpy as np, scipy.io as sio
from scipy.signal import welch, butter, sosfiltfilt
from concurrent.futures import ProcessPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
R2 = os.path.dirname(HERE)
R1 = os.path.dirname(R2)
sys.path.insert(0, f"{R1}/code")
import importlib.util
spec = importlib.util.spec_from_file_location("r1x", f"{R1}/code/01_extract.py"); r1x = importlib.util.module_from_spec(spec); spec.loader.exec_module(r1x)
r1x.DATA = f"{R2}/data"                      # raw goes to round2/data (git-ignored), deleted after extraction
FEATS = f"{R2}/feats"
FS = 500
SOS = butter(4, 0.5, 'highpass', fs=FS, output='sos')
LAB = [str(l) for l in np.loadtxt(f"{R1}/data/channels.csv", dtype=str, delimiter=",")]


def robz(x):
    m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)); return (x - m) / s


def mastoid_pair(bad):
    for a, b in (("TP9", "TP10"), ("TP7", "TP8")):
        if not bad[LAB.index(a)] and not bad[LAB.index(b)]:
            return a, b
    raise RuntimeError("no mastoid pair")


def rest_psd(x, good, pair):
    x = sosfiltfilt(SOS, np.asarray(x, float), axis=1)
    car = x - x[good].mean(0, keepdims=True)
    lm = x - 0.5 * (x[LAB.index(pair[0])] + x[LAB.index(pair[1])])[None]
    win, step = 2 * FS, FS
    starts = np.arange(0, x.shape[1] - win + 1, step)
    def psd(d):
        segs = np.stack([d[:, s:s + win] for s in starts])
        return welch(segs, fs=FS, nperseg=win, noverlap=0, window='hann', axis=-1)[1][..., :91]
    # round-1 window rule (identical code path): broadband robust-z on raw-ref + 200 uV ptp on CAR
    praw = psd(x)
    bb = np.log10(praw[:, good][:, :, 2:91].mean(-1)); wok = np.abs(robz(np.median(bb, 1))) < 3
    ptp = np.array([np.ptp(car[good, s:s + win], axis=1).max() for s in starts])
    wok2 = wok & (ptp < 200)
    if wok2.sum() >= 0.5 * len(starts): wok = wok2
    del praw
    out = {}
    for nm, d in (("lm", lm), ("car", car)):
        p = psd(d)[wok]
        out[nm] = p.mean(0).astype(np.float32)
        out[nm + "_odd"] = p[0::2].mean(0).astype(np.float32); out[nm + "_even"] = p[1::2].mean(0).astype(np.float32)
    out["nwin_ok"] = int(wok.sum())
    return out


def _process(item):
    name, off, csize, usize = item
    sub = os.path.basename(name)[:-4]
    out = f"{FEATS}/{sub}.npz"
    if os.path.exists(out):
        return sub, "cached"
    bad = np.load(f"{R1}/feats/{sub}.npz", allow_pickle=True)["bad"].astype(bool)
    good = ~bad
    pair = mastoid_pair(bad)
    path = r1x.fetch(name, off, csize, usize)
    m = sio.loadmat(path, squeeze_me=True, struct_as_record=False)
    e = m["eeg"]
    R = {}
    for tag, x in (("pre", e.preExperimentRest), ("post", e.postExperimentRest)):
        x = np.asarray(x, float)
        if x.ndim == 2 and x.shape[1] > 10 * FS:
            r = rest_psd(x, good, pair)
            for k, v in r.items(): R[f"{tag}_{k}"] = v
    nch = len(LAB)
    TB = {k: np.full((50, nch, 91), np.nan, np.float32) for k in ("tb_lm", "tb_car")}
    for i in range(min(50, len(e.trialBaseline))):
        d = e.trialBaseline[i]
        if np.ndim(d) != 2 or d.shape[1] < 2 * FS:
            continue
        d = sosfiltfilt(SOS, np.asarray(d, float), axis=1)
        dc = d - d[good].mean(0, keepdims=True)
        dl = d - 0.5 * (d[LAB.index(pair[0])] + d[LAB.index(pair[1])])[None]
        for nm, z in (("tb_lm", dl), ("tb_car", dc)):
            TB[nm][i] = welch(z, fs=FS, nperseg=2 * FS, noverlap=FS, window='hann', axis=-1)[1][:, :91]
    np.savez_compressed(out, bad=bad, ref_pair=np.array(pair), labels=np.array(LAB), f=np.arange(91) * 0.5, **R, **TB)
    os.remove(path)
    return sub, f"ok pair={pair} nwin_pre={R.get('pre_nwin_ok')}"


def process(item):
    try:
        return _process(item)
    except Exception as ex:
        import traceback; traceback.print_exc(); return item[0], "ERR " + repr(ex)


if __name__ == "__main__":
    os.makedirs(r1x.DATA, exist_ok=True); os.makedirs(FEATS, exist_ok=True)
    items = [tuple(v) for k, v in json.load(open(f"{R1}/data/zip_index.json")).items() if k.endswith(".mat")]
    items.sort(key=lambda t: int(os.path.basename(t[0])[1:-4]))
    if len(sys.argv) > 2:
        items = [t for t in items if os.path.basename(t[0])[:-4] in sys.argv[2].split(",")]
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    with ProcessPoolExecutor(nw) as ex:
        for sub, st in ex.map(process, items):
            print(sub, st, flush=True)
