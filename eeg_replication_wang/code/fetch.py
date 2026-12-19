"""Fetch single .mat members from the KiltHub zips via HTTP range requests (no full-zip download)."""
import json, os, time
from remotezip import RemoteZip
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FID = {'BCI2000Control': 64710750, 'EEGNetControl': 64710990, 'JointLearning': 64710999, 'TactileControl': 64710993}
def fetch(member, dest_dir=None):
    dest_dir = dest_dir or f"{ROOT}/data"; os.makedirs(dest_dir, exist_ok=True)
    out = os.path.join(dest_dir, member.replace('/', '__'))
    if os.path.exists(out): return out
    g = member.split('/')[0]
    for a in range(6):
        try:
            with RemoteZip(f"https://ndownloader.figshare.com/files/{FID[g]}") as z:
                with z.open(member) as src, open(out + '.part', 'wb') as dst:
                    while True:
                        b = src.read(1 << 22)
                        if not b: break
                        dst.write(b)
            os.replace(out + '.part', out); return out
        except Exception as e:
            print('retry', member, repr(e), flush=True); time.sleep(5 * (a + 1))
    raise RuntimeError('failed ' + member)
