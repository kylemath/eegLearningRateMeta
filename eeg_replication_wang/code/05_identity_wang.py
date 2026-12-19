"""Subject-identity check (EEG only, no behaviour): are any of the 39 folders the same person?
Spectral fingerprint = log10 trial-mean PSD (CAR, 2-40 Hz, 60 channels excl. CB1/CB2) per recording 'block'
(run0, session-1 runs, session-2 runs, ...). Features z-scored across recordings; Pearson similarity.
A folder pair whose cross-recording similarity is as high as typical within-folder similarity => same person."""
import glob, os, re, numpy as np, pandas as pd, itertools
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def block_vec(files):
    P = []
    for f in files:
        z = np.load(f, allow_pickle=True); a = z['all_car'].astype(float)
        a = a[~np.isnan(a).any((1, 2))]
        if len(a): P.append(a)
    P = np.concatenate(P); lab = [str(l).upper() for l in np.load(files[0])['labels']]
    keep = [i for i, l in enumerate(lab) if l not in ('CB1', 'CB2')]
    return np.log10(np.median(P, 0)[keep, 2:41]).ravel()
rows, V = [], []
for d in sorted(glob.glob(f"{ROOT}/feats/*__run0.npz")) if False else []: pass
fs = sorted(glob.glob(f"{ROOT}/feats/*.npz"))
blocks = {}
for f in fs:
    g, s, b = os.path.basename(f)[:-4].split('__')
    k = 'run0' if b.endswith('run0') else 'sess' + b.split('_sess')[1][:2]
    blocks.setdefault((g, s, k), []).append(f)
keys = sorted(blocks)
for k in keys: V.append(block_vec(blocks[k]))
V = np.array(V); Z = (V - V.mean(0)) / V.std(0); C = np.corrcoef(Z)
subj = np.array([f"{g}/{s}" for g, s, _ in keys])
same = subj[:, None] == subj[None, :]; off = ~np.eye(len(keys), dtype=bool)
print('n blocks', len(keys), 'within-folder similarity: median %.2f, 5th pct %.2f' % (np.median(C[same & off]), np.percentile(C[same & off], 5)))
print('between-folder similarity: median %.2f, 99.9th pct %.2f, max %.2f' % (np.median(C[~same]), np.percentile(C[~same], 99.9), C[~same].max()))
# folder-pair mean similarity
S = sorted(set(subj)); M = pd.DataFrame(index=S, columns=S, dtype=float)
for a, b in itertools.product(S, S):
    M.loc[a, b] = np.mean(C[np.ix_(subj == a, subj == b)][(off[np.ix_(subj == a, subj == b)])]) if a == b else np.mean(C[np.ix_(subj == a, subj == b)])
M.to_csv(f"{ROOT}/results/identity_similarity.csv")
pairs = [(M.loc[a, b], a, b) for a, b in itertools.combinations(S, 2)]
pairs.sort(reverse=True)
print('top between-folder pairs:'); [print('  %.2f %s %s' % p) for p in pairs[:12]]
print('within-folder mean similarity per folder (min 5):', sorted([(round(M.loc[a, a], 2), a) for a in S])[:5])
# run0 assignment check for duplicated run0 (EEGNetControl S003 / S007)
for g, s in (('EEGNetControl', 'S003'), ('EEGNetControl', 'S007')):
    i = keys.index((g, s, 'run0'))
    sims = {f"{gg}/{ss}": round(float(np.mean([C[i, j] for j, kk in enumerate(keys) if kk[:2] == (gg, ss) and kk[2] != 'run0'])), 2) for gg, ss in {(k[0], k[1]) for k in keys}}
    print('run0 of', g, s, 'best matching folders (non-run0 blocks):', sorted(sims.items(), key=lambda x: -x[1])[:4])

# ---- run0 -> folder matching, with features z-scored separately within run0 blocks and within session blocks ----
isr0 = np.array([k[2] == 'run0' for k in keys])
Z2 = V.copy()
for m in (isr0, ~isr0): Z2[m] = (V[m] - V[m].mean(0)) / V[m].std(0)
folders = sorted({(k[0], k[1]) for k in keys})
def fvec(gs, which):  # mean z-profile over session-1/2 blocks of a folder
    idx = [i for i, k in enumerate(keys) if (k[0], k[1]) == gs and k[2] in which]
    return Z2[idx].mean(0)
SV = np.array([fvec(gs, ('sess01', 'sess02')) for gs in folders])
# session-1 vs session-2 self-match rate (benchmark of the fingerprint)
S1 = np.array([fvec(gs, ('sess01',)) for gs in folders]); S2 = np.array([fvec(gs, ('sess02',)) for gs in folders])
ok = ~np.isnan(S2).any(1)
CC = np.corrcoef(np.vstack([S1[ok], S2[ok]]))[:ok.sum(), ok.sum():]
print('benchmark: sess01->sess02 self-match top-1 rate = %.2f (n=%d)' % (np.mean(CC.argmax(1) == np.arange(ok.sum())), ok.sum()))
out = []
for i, gs in enumerate(folders):
    r0 = Z2[keys.index((gs[0], gs[1], 'run0'))]
    c = np.array([np.corrcoef(r0, sv)[0, 1] for sv in SV]); order = np.argsort(-c)
    out.append(dict(folder='/'.join(gs), r_own=c[i], rank_own=int(np.where(order == i)[0][0]) + 1,
                    best='/'.join(folders[order[0]]), r_best=c[order[0]]))
O = pd.DataFrame(out); O.to_csv(f"{ROOT}/results/run0_identity_match.csv", index=False)
pd.set_option('display.width', 200); print(O.round(2).to_string())
print('run0 self-match top-1 rate by group:', O.assign(g=O.folder.str.split('/').str[0]).groupby('g').rank_own.apply(lambda x: np.mean(x == 1)).round(2).to_dict())

# ---- do any two folders contain the same person? session-1 vs session-2 cross-folder similarity ----
fo = [f for f, k in zip(folders, ok) if k]
d = np.diag(CC); offd = CC[~np.eye(len(CC), dtype=bool)]
print('sess01 vs sess02 similarity: same folder median %.2f (min %.2f); different folders median %.2f, max %.2f' % (np.median(d), d.min(), np.median(offd), offd.max()))
i, j = np.unravel_index(np.argmax(np.where(np.eye(len(CC), dtype=bool), -9, CC)), CC.shape)
print('most similar different-folder pair:', fo[i], fo[j], round(CC[i, j], 2))

# ---- best cross-folder partner of every folder (session blocks only, run0 excluded), vs null ----
FV = np.array([Z2[[i for i, k in enumerate(keys) if (k[0], k[1]) == gs and k[2] != 'run0']].mean(0) for gs in folders])
# split-half within folder (odd vs even session blocks) as the "same person" benchmark
def half(gs, par):
    idx = [i for i, k in enumerate(keys) if (k[0], k[1]) == gs and k[2] != 'run0']
    return Z2[idx[par::2]].mean(0)
H1 = np.array([half(gs, 0) for gs in folders]); H2 = np.array([half(gs, 1) for gs in folders])
selfr = np.array([np.corrcoef(H1[i], H2[i])[0, 1] for i in range(len(folders))])
CF = np.corrcoef(FV); np.fill_diagonal(CF, np.nan)
print('folder self split-half similarity: median %.2f, min %.2f' % (np.median(selfr), selfr.min()))
offv = CF[~np.isnan(CF)]
print('cross-folder similarity: median %.2f, 95th %.2f, 99th %.2f, max %.2f' % (np.median(offv), *np.percentile(offv, [95, 99]), np.nanmax(CF)))
rows = []
for i, gs in enumerate(folders):
    j = np.nanargmax(CF[i]); rows.append(dict(folder='/'.join(gs), self_splithalf=selfr[i], best_other='/'.join(folders[j]), r_best_other=CF[i, j]))
BP = pd.DataFrame(rows); BP.to_csv(f"{ROOT}/results/identity_best_partner.csv", index=False)
print(BP.sort_values('r_best_other', ascending=False).head(10).round(2).to_string())
