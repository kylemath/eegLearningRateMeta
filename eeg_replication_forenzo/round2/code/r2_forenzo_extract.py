"""Round 2 extraction (PREREG2.md). Day-1 runs only (Session1 LR/UD), fetched member-by-member from each subject zip
with HTTP range requests (central directory read remotely), inflated to a temp .mat, processed, deleted.

Per run: 64 labelled channels, demean, 0.5 Hz 4th-order zero-phase Butterworth high-pass on the continuous run, then
three references computed on the time series:
  mast = (M1+M2)/2 ; tp = (TP7+TP8)/2 ; car = round-1 CAR (mean of good non-CB, non-mastoid channels)
Spectra (Welch 1 s Hann, 50% overlap, 1 Hz bins 0..40):
  iti  : per trial, [latency-3000, latency-2000) ms  (round-1 primary pre-cue gap)
  cont : whole-run 1 s segments (non-overlapping start grid of 500 ms), each segment's spectrum kept as
         per-run mean after robust-z rejection (|z|>3 of mean 1-40 Hz log power over good channels, mast ref)
Noise flags per run (robust z of log variance over the 64 channels; z>3, z<-6, flat).
Usage: python r2_forenzo_extract.py [nworkers] [Subject01,Subject02...]"""
import json, os, struct, subprocess, sys, time, zlib, zipfile, urllib.request, numpy as np, h5py
from scipy.signal import welch, butter, sosfiltfilt
from concurrent.futures import ProcessPoolExecutor
R2 = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R1 = os.path.dirname(R2)
DATA, FEATS = f"{R2}/data", f"{R2}/feats"
os.makedirs(DATA, exist_ok=True); os.makedirs(FEATS, exist_ok=True)
SOS = butter(4, 0.5, 'highpass', fs=1000, output='sos')
NB = 41
URL = "https://ndownloader.figshare.com/files/{}"

class RangeFile:
    """minimal seekable read-only HTTP file for zipfile central-directory parsing"""
    def __init__(self, fid, size): self.fid, self.size, self.pos = fid, size, 0
    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else (self.pos + off if whence == 1 else self.size + off); return self.pos
    def tell(self): return self.pos
    def seekable(self): return True
    def read(self, n=-1):
        if n is None or n < 0: n = self.size - self.pos
        if n == 0: return b''
        b = get_range(self.fid, self.pos, min(self.pos + n, self.size) - 1); self.pos += len(b); return b

def get_range(fid, a, b):
    for att in range(10):
        try:
            req = urllib.request.Request(URL.format(fid), headers={'Range': f'bytes={a}-{b}'})
            with urllib.request.urlopen(req, timeout=120) as r: d = r.read()
            if len(d) == b - a + 1: return d
        except Exception as e:
            err = e
        time.sleep(3 + 3 * att)
    raise IOError(f'range {fid} {a}-{b} failed')

def fetch_member(fid, zi, out):
    """download one member's local header+data via curl range, inflate to out"""
    a = zi.header_offset
    hdr = get_range(fid, a, a + 29)
    assert hdr[:4] == b'PK\x03\x04'
    nlen, xlen = struct.unpack('<HH', hdr[26:30])
    start = a + 30 + nlen + xlen; end = start + zi.compress_size - 1
    raw = f"{out}.raw"
    for att in range(8):
        if os.path.exists(raw): os.remove(raw)
        subprocess.run(["curl", "-sL", "--retry", "10", "--retry-delay", "5", "-r", f"{start}-{end}", "-o", raw, URL.format(fid)])
        if os.path.exists(raw) and os.path.getsize(raw) == zi.compress_size: break
        time.sleep(5)
    else: raise IOError('member download failed ' + zi.filename)
    if zi.compress_type == 8:
        dec = zlib.decompressobj(-15); crc = 0
        with open(raw, 'rb') as src, open(out, 'wb') as dst:
            while True:
                b = src.read(1 << 24)
                if not b: break
                o = dec.decompress(b); crc = zlib.crc32(o, crc); dst.write(o)
            o = dec.flush(); crc = zlib.crc32(o, crc); dst.write(o)
        os.remove(raw)
    else:
        os.rename(raw, out); crc = zlib.crc32(open(out, 'rb').read())
    assert crc == zi.CRC and os.path.getsize(out) == zi.file_size, 'CRC/size mismatch ' + zi.filename

def h5str(f, ds): return ''.join(chr(c) for c in np.asarray(ds).ravel())
def read_run(path):
    with h5py.File(path, 'r') as f:
        e = f['eeg']
        labels = [h5str(f, f[r]) for r in np.asarray(e['labels']).ravel()]
        X = np.asarray(e['data'], dtype=np.float64).T
        ev = e['event']
        lat = np.array([float(np.asarray(f[r]).ravel()[0]) for r in np.asarray(ev['latency']).ravel()])
        info = dict(axis=h5str(f, e['axis']), task=h5str(f, e['task']), session=h5str(f, e['session']),
                    run=h5str(f, e['run']), subject=h5str(f, e['subject']), fs=float(np.asarray(e['fs']).ravel()[0]))
        outcome = np.asarray(e['outcome'], float).ravel()
    return labels, X, info, lat, outcome

def psd(x):
    f, p = welch(x, fs=1000, nperseg=1000, noverlap=500, axis=-1); return p[..., :NB]

def process_run(path):
    labels, X, info, lat, outcome = read_run(path)
    lab = labels[:64]; d = X[:64]; d = d - d.mean(1, keepdims=True)
    d = sosfiltfilt(SOS, d, axis=1)
    v = d.var(1); lv = np.log10(v + 1e-12); med = np.median(lv); mad = 1.4826 * np.median(np.abs(lv - med))
    z = (lv - med) / (mad if mad > 0 else 1)
    noisy = (z > 3) | (z < -6) | (v < 1e-6)
    I = {l: i for i, l in enumerate(lab)}
    carset = np.array([l not in ('CB1', 'CB2', 'M1', 'M2') for l in lab]) & ~noisy
    refs = {'mast': (d[I['M1']] + d[I['M2']]) / 2, 'tp': (d[I['TP7']] + d[I['TP8']]) / 2, 'car': d[carset].mean(0)}
    T = d.shape[1]; n = len(lat)
    # mastoid validity diagnostics (8-12 Hz band, recorded reference): corr with ipsilateral TP and max |corr| with any scalp ch
    da = sosfiltfilt(butter(4, [8, 12], 'band', fs=1000, output='sos'), d, axis=1)
    Cm = np.corrcoef(da); scalp = [i for i, l in enumerate(lab) if l not in ('M1', 'M2', 'CB1', 'CB2')]
    diag = dict(r_M1_TP7=float(Cm[I['M1'], I['TP7']]), r_M2_TP8=float(Cm[I['M2'], I['TP8']]), r_M1_M2=float(Cm[I['M1'], I['M2']]),
                r_TP7_TP8=float(Cm[I['TP7'], I['TP8']]),
                maxr_M1=float(np.nanmax(np.abs(Cm[I['M1'], scalp]))), maxr_M2=float(np.nanmax(np.abs(Cm[I['M2'], scalp]))),
                sd_M1=float(d[I['M1']].std()), sd_M2=float(d[I['M2']].std()), sd_TP7=float(d[I['TP7']].std()),
                sd_TP8=float(d[I['TP8']].std()), sd_med=float(np.median(d[scalp].std(1))))
    out = {}
    good_nm = ~noisy & np.array([l not in ('CB1', 'CB2', 'M1', 'M2') for l in lab])
    for rn, ref in refs.items():
        dr = (d - ref[None]).astype(np.float32)
        P = np.full((n, 64, NB), np.nan, np.float32)
        for i, L in enumerate(lat):
            L = int(round(L)) - 1
            if L - 3000 < 0 or L - 2000 > T: continue
            P[i] = psd(dr[:, L - 3000:L - 2000])
        out[f'iti_{rn}'] = P
        # continuous: 1 s segments, 500 ms hop, over whole run
        nseg = (T - 1000) // 500 + 1
        idx = np.arange(nseg)[:, None] * 500 + np.arange(1000)[None]
        S = np.empty((nseg, 64, NB), np.float32)
        for k0 in range(0, nseg, 200):
            seg = dr[:, idx[k0:k0 + 200]].transpose(1, 0, 2)     # segs x ch x 1000
            f, p = welch(seg, fs=1000, nperseg=1000, noverlap=0, axis=-1)
            S[k0:k0 + 200] = p[..., :NB]
        out[f'contseg_{rn}'] = S
    # segment rejection defined once (mast ref) and applied to all refs
    lb = np.log10(out['contseg_mast'][:, good_nm, 1:41].mean(-1)).mean(1)
    m = np.median(lb); s = 1.4826 * np.median(np.abs(lb - m)); keepseg = np.abs((lb - m) / (s if s > 0 else 1)) < 3
    for rn in refs:
        out[f'cont_{rn}'] = out.pop(f'contseg_{rn}')[keepseg].mean(0)
    out['n_seg'] = int(keepseg.sum()); out['n_seg_total'] = int(len(keepseg))
    out['diag'] = diag
    return lab, info, lat, outcome, np.where(noisy)[0], out, T

def process(item):
    try: return _process(item)
    except Exception as e:
        import traceback; return item[0], 'ERR ' + repr(e) + traceback.format_exc()[-800:]

def _process(item):
    name, fid, size = item
    subj = name[:-4]; out = f"{FEATS}/{subj}.npz"
    if os.path.exists(out): return name, 'cached'
    zf = zipfile.ZipFile(RangeFile(fid, size))
    mem = sorted([m for m in zf.infolist() if m.filename.endswith('.mat') and
                  ('_Session1_LR_' in m.filename or '_Session1_UD_' in m.filename)], key=lambda m: m.filename)
    runs = []; tmp = f"{DATA}/{subj}_r2tmp.mat"
    for m in mem:
        fetch_member(fid, m, tmp)
        lab, info, lat, outcome, noisy, feats, T = process_run(tmp)
        os.remove(tmp)
        info['file'] = os.path.basename(m.filename); info['n_samples'] = T; info['noisy'] = noisy.tolist()
        info['n_seg'] = feats.pop('n_seg'); info['n_seg_total'] = feats.pop('n_seg_total'); info['diag'] = feats.pop('diag')
        runs.append((info, lat, outcome, feats))
    R = len(runs); ntr = max(len(r[1]) for r in runs)
    save = dict(labels=np.array(lab), runinfo=json.dumps([r[0] for r in runs]))
    for k in ('latency', 'outcome'):
        A = np.full((R, ntr), np.nan)
        for j, r in enumerate(runs): A[j, :len(r[1 if k == 'latency' else 2])] = r[1 if k == 'latency' else 2]
        save[k] = A
    for k in runs[0][3]:
        if k.startswith('iti_'):
            A = np.full((R, ntr, 64, NB), np.nan, np.float32)
            for j, r in enumerate(runs): A[j, :r[3][k].shape[0]] = r[3][k]
        else:
            A = np.stack([r[3][k] for r in runs]).astype(np.float32)
        save[k] = A
    np.savez_compressed(out, **save)
    return name, f'ok {R} runs'

if __name__ == '__main__':
    art = json.load(open(f"{R1}/art.json"))
    items = [(f['name'], f['id'], f['size']) for f in art['files'] if f['name'].endswith('.zip')]
    if len(sys.argv) > 2: items = [it for it in items if it[0][:-4] in sys.argv[2].split(',')]
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    with ProcessPoolExecutor(nw) as ex:
        for name, st in ex.map(process, items):
            print(time.strftime('%H:%M:%S'), name, st, flush=True)
