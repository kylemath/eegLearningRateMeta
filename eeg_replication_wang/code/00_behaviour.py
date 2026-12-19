"""Build the run-level behaviour table from feats/*.npz (no EEG used). Output: results/run_table.csv
Columns: group, subj, sess (0 = run0 screening), run, label, task_type, fmt (cell=BCI2000-style, array=EEGNet-style),
n_trials, hits, misses, aborts, pvc = hits/(hits+misses) (Stieger definition, aborts excluded),
pvc_force = (hits+forcehit)/n (aborts resolved by final direction, when available), online_acc = mean trial online_acc,
feedback (whether behavioural outcomes exist), median trial length (samples)."""
import glob, json, os, re, numpy as np, pandas as pd
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

def run_table():
    rows = []
    for f in sorted(glob.glob(f"{ROOT}/feats/*.npz")):
        g, s, b = os.path.basename(f)[:-4].split('__')
        z = np.load(f, allow_pickle=True); meta = json.loads(str(z['meta']))
        m = re.match(r'S\d+_(?:sess(\d+)_run(\d+)(UD)?|run0)$', b)
        sess = int(m.group(1)) if m.group(1) else 0; run = int(m.group(2)) if m.group(2) else 0
        d = dict(group=g, subj=f"{g}_{s}", sid=s, sess=sess, run=run, label=b.split('_', 1)[1], task_type=meta.get('task_type'),
                 fmt='cell' if 'cell' in meta.get('signal_format', '') else 'array', n_trials=len(z['nsamp']),
                 med_len=float(np.median(z['nsamp'])))
        tg = set(np.unique(z['tab_target_label'][~np.isnan(z['tab_target_label'].astype(float))]).astype(int).tolist())
        d['targets'] = ''.join(map(str, sorted(tg)))
        fb = 'tab_hit' in z.files
        d['feedback'] = fb
        if fb:
            h, mi, ab = (np.nansum(z[f'tab_{k}'].astype(float)) for k in ('hit', 'miss', 'abort'))
            d.update(hits=h, misses=mi, aborts=ab, pvc=100 * h / (h + mi) if h + mi > 0 else np.nan)
            if 'tab_forcehit' in z.files:
                d['pvc_force'] = 100 * (h + np.nansum(z['tab_forcehit'].astype(float))) / d['n_trials']
            d['online_acc'] = 100 * np.nanmean(z['tab_online_acc'].astype(float)) if 'tab_online_acc' in z.files else np.nan
        rows.append(d)
    T = pd.DataFrame(rows)
    # task dimension: 1D (LR / UD / '1D') vs 2D
    # task class from TARGET CODES (meta.task_type says '1D' for 2D EEGNet sessions >= 3):
    #   array (EEGNet) runs: targets {0,1} -> LR ; any of {2,3} present -> 2D
    #   cell (BCI2000) runs: task_type BCI2000_UD -> UD ; '2D' (targets 1-4) -> 2D ; otherwise LR
    def tclass(r):
        if r.fmt == 'array': return '2D' if set(r.targets) & set('23') else 'LR'
        t = r.task_type.upper()
        return '2D' if '2D' in t else ('UD' if 'UD' in t else 'LR')
    T['tclass'] = T.apply(tclass, axis=1)
    return T

if __name__ == '__main__':
    T = run_table(); os.makedirs(f"{ROOT}/results", exist_ok=True); T.to_csv(f"{ROOT}/results/run_table.csv", index=False)
    pd.set_option('display.width', 250, 'display.max_rows', 500)
    print(T.groupby(['group', 'sess', 'tclass', 'task_type', 'fmt', 'feedback']).agg(n=('subj', 'size'), subj=('subj', 'nunique'),
          trials=('n_trials', 'median'), pvc=('pvc', 'mean'), oacc=('online_acc', 'mean')).round(1))
