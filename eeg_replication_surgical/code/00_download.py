"""Download the FLS EEG EDF files from the PhysioNet open-data S3 mirror (same files as
https://physionet.org/files/eeg-eye-gaze-for-fls-tasks/1.0.0/, which was ~10 kB/s per file).
Verifies SHA256 against SHA256SUMS.txt. Resumable. Usage: python 00_download.py [nworkers]"""
import hashlib, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = f"{ROOT}/data"
BASE = "https://physionet-open.s3.amazonaws.com/eeg-eye-gaze-for-fls-tasks/1.0.0/"
os.makedirs(f"{DATA}/EEG_FLS", exist_ok=True)
sums = {}
for line in open(f"{DATA}/SHA256SUMS.txt"):
    h, p = line.split()
    if p.startswith('EEG_FLS/'): sums[p] = h

def sha(path):
    m = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''): m.update(b)
    return m.hexdigest()

def get(p):
    out = f"{DATA}/{p}"
    for _ in range(5):
        if os.path.exists(out) and sha(out) == sums[p]: return p, 'ok'
        subprocess.run(["curl", "-s", "--retry", "5", "-o", out, BASE + p])
    return p, 'FAILED'

if __name__ == '__main__':
    nw = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    with ThreadPoolExecutor(nw) as ex:
        res = list(ex.map(get, sorted(sums)))
    bad = [p for p, s in res if s != 'ok']
    print(f"{len(res) - len(bad)} ok, {len(bad)} failed", bad)
