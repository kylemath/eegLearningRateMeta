"""Stream EEG-VML (Zenodo 1434949) per-subject .mat files out of the 18 GB zip with HTTP range requests,
extract small features, delete the raw .mat.

Per subject, saved to feats/S<k>.npz:
  - motion trajectories (Trial Go phase, 960 Hz, X/Y/Z), as a float32 object array (250 trials; empty = invalid trial)
  - phase lengths (EEG samples) of baseline/planning/go/reward per trial
  - pre- and post-experiment rest (eyes open, 5 min, 120 ch, 500 Hz): Welch PSD (2 s Hann, 1 s step, 0.5 Hz bins, 0-45 Hz)
    after 0.5 Hz high-pass; mean over clean windows; also odd/even-window halves (split-half reliability);
    raw reference (TPP9h) and common average reference (CAR over good channels)
  - trial baseline phase (5 s, "do nothing", blank screen) per trial: Welch PSD (1 s Hann, 50% overlap, 1 Hz bins, 0-45 Hz),
    raw and CAR
  - bad-channel mask from the pre-experiment rest (flat or robust-z > 3 in log SD)
Usage: python 01_extract.py [nworkers]   (resumable; skips subjects already in feats/)
"""
import os, sys, struct, subprocess, zlib, json, numpy as np, scipy.io as sio
from scipy.signal import welch, butter, sosfiltfilt
from concurrent.futures import ProcessPoolExecutor

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA, FEATS = f"{ROOT}/data", f"{ROOT}/feats"
URL = "https://zenodo.org/api/records/1434949/files/EEG-VML_Dataset.zip/content"
FS = 500
SOS = butter(4, 0.5, 'highpass', fs=FS, output='sos')
SOS_BP = butter(4, [1, 40], 'bandpass', fs=FS, output='sos')


def robz(x):
    m = np.nanmedian(x); s = 1.4826 * np.nanmedian(np.abs(x - m)); return (x - m) / s


def fetch(name, off, csize, usize):
    """Range-request the local file header + compressed data of one zip member, inflate to DATA/<name>."""
    out = f"{DATA}/{os.path.basename(name)}"
    if os.path.exists(out) and os.path.getsize(out) == usize:
        return out
    raw = out + ".deflate"
    end = off + 30 + 1024 + csize
    for attempt in range(8):
        have = os.path.getsize(raw) if os.path.exists(raw) else 0
        if have >= end - off + 1:
            break
        subprocess.run(["curl", "-sL", "--retry", "10", "--retry-delay", "5", "-r", f"{off + have}-{end}", "-o", raw + ".part", URL])
        if os.path.exists(raw + ".part"):
            with open(raw, "ab") as f, open(raw + ".part", "rb") as g:
                f.write(g.read())
            os.remove(raw + ".part")
    with open(raw, "rb") as f:
        hdr = f.read(30)
        sig, ver, flag, meth, t, d, crc, cs, us, nlen, xlen = struct.unpack("<IHHHHHIIIHH", hdr)
        assert sig == 0x04034b50 and meth == 8, (sig, meth)
        f.seek(30 + nlen + xlen)
        dec = zlib.decompressobj(-15); left = csize; crc_c = 0
        with open(out, "wb") as o:
            while left > 0:
                chunk = f.read(min(left, 1 << 24)); left -= len(chunk)
                if not chunk: break
                b = dec.decompress(chunk); o.write(b)
            o.write(dec.flush())
    os.remove(raw)
    assert os.path.getsize(out) == usize, (out, os.path.getsize(out), usize)
    return out


def rest_feats(x, good):
    """x: ch x time (rest). Returns dict of PSDs (raw, car) mean over clean windows + halves."""
    x = sosfiltfilt(SOS, x, axis=1)
    car = x - x[good].mean(0, keepdims=True)
    res = {}
    win, step = 2 * FS, FS
    starts = np.arange(0, x.shape[1] - win + 1, step)
    for nm, d in (("raw", x), ("car", car)):
        segs = np.stack([d[:, s:s + win] for s in starts])          # nwin x ch x win
        f, p = welch(segs, fs=FS, nperseg=win, noverlap=0, window='hann', axis=-1)  # single Hann window per segment
        p = p[..., :91].astype(np.float64)                           # 0..45 Hz, 0.5 Hz bins
        if nm == "raw":
            bb = np.log10(p[:, good][:, :, 2:91].mean(-1))           # nwin x goodch, 1-45 Hz broadband
            wscore = np.median(bb, 1)
            wok = np.abs(robz(wscore)) < 3
            # also reject windows with any good channel > 200 uV peak-to-peak after HP (gross artifact) if not too many
            ptp = np.array([np.ptp(car[good, s:s + win], axis=1).max() for s in starts])
            wok2 = wok & (ptp < 200)
            if wok2.sum() >= 0.5 * len(starts): wok = wok2
        idx = np.where(wok)[0]
        res[f"{nm}_mean"] = p[idx].mean(0).astype(np.float32)
        res[f"{nm}_odd"] = p[idx[0::2]].mean(0).astype(np.float32)
        res[f"{nm}_even"] = p[idx[1::2]].mean(0).astype(np.float32)
        res[f"{nm}_h1"] = p[idx[idx < len(starts) // 2]].mean(0).astype(np.float32)
        res[f"{nm}_h2"] = p[idx[idx >= len(starts) // 2]].mean(0).astype(np.float32)
    res["n_win"] = len(starts); res["n_win_ok"] = int(wok.sum())
    return res


def process(item):
    try:
        return _process(item)
    except Exception as e:
        import traceback; traceback.print_exc()
        return item[0], "ERR " + repr(e)


def _process(item):
    name, off, csize, usize = item
    sub = os.path.basename(name)[:-4]
    out = f"{FEATS}/{sub}.npz"
    if os.path.exists(out):
        return sub, "cached"
    path = fetch(name, off, csize, usize)
    m = sio.loadmat(path, squeeze_me=True, struct_as_record=False)
    e, mo = m["eeg"], m["motion"]
    pre = np.asarray(e.preExperimentRest, float); post = np.asarray(e.postExperimentRest, float)
    nch = pre.shape[0]
    # bad channels from pre-rest: 1-40 Hz band-pass, median-referenced (so channels near the TPP9h reference are not
    # mistaken for flat); bad = flat (SD<0.5 uV) | |robust z of log SD| > 5 | 95th-pct |corr| with other channels < 0.4 |
    # extreme line noise (robust z of log 48-52 Hz / 1-40 Hz power ratio > 5 and ratio > 1). Conservative by design:
    # blink-dominated frontal channels are NOT excluded (they stay correlated with neighbours).
    xb = sosfiltfilt(SOS_BP, pre, axis=1); xm = xb - np.median(xb, 0, keepdims=True)
    sd = xm.std(1); lz = robz(np.log10(sd + 1e-12))
    C = np.corrcoef(xm[:, ::5]); np.fill_diagonal(C, np.nan); top = np.nanpercentile(np.abs(C), 95, axis=1)
    f, pl = welch(pre - np.median(pre, 0, keepdims=True), fs=FS, nperseg=2 * FS, axis=1)
    lnr = np.log10(pl[:, (f >= 48) & (f <= 52)].mean(1) / pl[:, (f >= 1) & (f <= 40)].mean(1))
    reasons = {'flat': sd < 0.5, 'sd': np.abs(lz) > 5, 'corr': top < 0.4, 'line': (robz(lnr) > 5) & (lnr > 0)}
    bad = np.zeros(pre.shape[0], bool)
    for v in reasons.values(): bad |= v
    del xb, xm
    good = ~bad
    R = {}
    for tag, x in (("pre", pre), ("post", post)):
        if x.ndim == 2 and x.shape[1] > 10 * FS:
            for k, v in rest_feats(x, good).items():
                R[f"rest{tag}_{k}"] = v
    # trial baseline PSDs
    nT = len(e.trialBaseline)
    TB = {k: np.full((nT, nch, 46), np.nan, np.float32) for k in ("tb_raw", "tb_car")}
    tb_ptp = np.full(nT, np.nan, np.float32)
    lens = np.zeros((nT, 4), int)
    for i in range(nT):
        for j, ph in enumerate(("trialBaseline", "trialPlanning", "trialGo", "trialReward")):
            v = getattr(e, ph)[i]; lens[i, j] = v.shape[1] if np.ndim(v) == 2 else 0
        d = e.trialBaseline[i]
        if np.ndim(d) != 2 or d.shape[1] < 2 * FS:
            continue
        d = sosfiltfilt(SOS, np.asarray(d, float), axis=1)
        dc = d - d[good].mean(0, keepdims=True)
        for nm, z in (("tb_raw", d), ("tb_car", dc)):
            f, p = welch(z, fs=FS, nperseg=FS, noverlap=FS // 2, axis=-1)
            TB[nm][i] = p[:, :46]
        tb_ptp[i] = np.ptp(dc[good][:, FS // 4:-FS // 4], axis=1).max()
    motion = np.empty(len(mo), object)
    for i, x in enumerate(mo):
        motion[i] = np.asarray(x, np.float32).reshape(-1, 3) if np.size(x) else np.zeros((0, 3), np.float32)
    labels = np.loadtxt(f"{DATA}/channels.csv", dtype=str, delimiter=",")
    info = dict(id=str(e.id), age=str(e.age), date=str(e.recordingDate), nch=int(nch), n_bad=int(bad.sum()),
                pre_len=int(pre.shape[-1]), post_len=int(post.shape[-1]))
    np.savez_compressed(out, motion=motion, lens=lens, bad=bad, bad_reasons=json.dumps({k: [int(i) for i in np.where(v)[0]] for k, v in reasons.items()}),
                        chan_top_corr=top.astype(np.float32), chan_line=lnr.astype(np.float32), labels=labels, info=json.dumps(info), tb_ptp=tb_ptp,
                        f_rest=np.arange(91) * 0.5, f_tb=np.arange(46.), **R, **TB)
    os.remove(path)
    return sub, f"ok bad={int(bad.sum())} " + json.dumps(info)


if __name__ == "__main__":
    from remotezip import RemoteZip
    os.makedirs(DATA, exist_ok=True); os.makedirs(FEATS, exist_ok=True)
    idx = f"{DATA}/zip_index.json"
    if not os.path.exists(idx):
        with RemoteZip(URL) as z:
            json.dump({i.filename: (i.filename, i.header_offset, i.compress_size, i.file_size) for i in z.infolist()}, open(idx, "w"))
    items = [tuple(v) for k, v in json.load(open(idx)).items() if k.endswith(".mat")]
    items.sort(key=lambda t: int(os.path.basename(t[0])[1:-4]))
    if len(sys.argv) > 2:
        items = [t for t in items if os.path.basename(t[0])[:-4] in sys.argv[2].split(",")]
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    with ProcessPoolExecutor(nw) as ex:
        for sub, st in ex.map(process, items):
            print(sub, st, flush=True)
