"""Verify feature files: every subject must have 12 resting npz (RS_Beg/End x EC/EO x S1-3), 3 MATB npz (S1)
and 9 MATB behaviour .mat files, all loadable. Removes corrupted files and the .done flag of incomplete subjects
so that 01_extract.py re-extracts them. Prints a summary."""
import os, glob, numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); F = f"{ROOT}/feats"
RS = ['RS_Beg_EC', 'RS_Beg_EO', 'RS_End_EC', 'RS_End_EO']; MATB = ['MATBeasy', 'MATBmed', 'MATBdiff']
bad_subj = []
for s in range(1, 30):
    tag = f"sub-{s:02d}"; miss = []
    exp = [f"{tag}_ses-S{k}_{r}.npz" for k in (1, 2, 3) for r in RS] + [f"{tag}_ses-S1_{r}.npz" for r in MATB]
    for e in exp:
        p = f"{F}/{e}"
        if not os.path.exists(p): miss.append(e); continue
        try:
            z = np.load(p, allow_pickle=True)
            P = z['psd_car']; assert P.ndim == 3 and P.shape[2] == 41 and P.shape[0] >= 20 and np.isfinite(P).all()
            assert len(z['labels']) == P.shape[1] and z['psd_raw'].shape == P.shape
        except Exception as ex:
            miss.append(e + f' CORRUPT {ex!r}'); os.remove(p)
    for k in (1, 2, 3):
        for lv in ('Easy', 'Med', 'Diff'):
            p = f"{F}/behav/{tag}_ses-S{k}_MATB_{lv}.mat"
            if not os.path.exists(p) or os.path.getsize(p) < 1000: miss.append(os.path.basename(p))
    if miss:
        bad_subj.append(s); print(tag, 'INCOMPLETE:', miss)
        if os.path.exists(f"{F}/{tag}.done"): os.remove(f"{F}/{tag}.done")
print('complete subjects:', 29 - len(bad_subj), 'incomplete:', bad_subj)
