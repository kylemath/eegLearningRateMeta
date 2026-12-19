import os, subprocess, hashlib
from concurrent.futures import ThreadPoolExecutor
D='/Users/kylemathewson/eegLearn/eeg_replication_surgical/data/ras'
B='https://physionet-open.s3.amazonaws.com/eeg-eye-gaze-data/1.0.0/'
sums=dict((l.split()[1],l.split()[0]) for l in open(f'{D}/SHA256SUMS.txt'))
want=[l.strip() for l in open(f'{D}/want.txt')]
def sha(p):
    m=hashlib.sha256(); m.update(open(p,'rb').read()); return m.hexdigest()
def get(p):
    out=f'{D}/{p}'
    for _ in range(4):
        if os.path.exists(out) and sha(out)==sums[p]: return p,'ok'
        subprocess.run(['curl','-s','--retry','5','-o',out,B+p])
    return p,'FAIL'
with ThreadPoolExecutor(8) as ex: r=list(ex.map(get,want))
print(sum(s=='ok' for _,s in r),'ok', [p for p,s in r if s!='ok'])
