"""39a_analysis07_build_mixtures.py — Secondary analysis. pseudo-bulk mixtures with known composition for deconvolution validation.
Leave-one-dataset-out (LODO): for each of the 4 atlas datasets D, mixtures are built only from cells of D, and the
references (NNLS pseudobulk-CPM reference; BayesPrism single-cell subsample) are built only from the other 3 datasets.
75 mixtures per D (300 total): 38 'control-like' (Dirichlet, high SMC, low immune) and 37 'AAA-like' (low SMC, high
immune). 1,500 cells per mixture; per-type cell numbers multinomial; cells drawn with replacement from D (some types
have < 100 cells in some datasets). Truth recorded as cell fraction and as UMI (mRNA) fraction. Genes: the 29,383
reference genes. Seed 20261207. Env: aaa-sc."""
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, scipy.io as sio, os
B = (__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/'); OUT = B + 'processed/audit/phase2/analysis07_mixtures/'; os.makedirs(OUT, exist_ok=True)
TYPES = ["B","DC","Endothelial","Fibroblast","Macrophage_Mono","Mast","NK","Neutrophil","Pericyte","Plasma","SMC","T"]
rng = np.random.default_rng(20261207)
A = ad.read_h5ad(B + 'processed/scrna/atlas_publication.h5ad')
genes = pd.read_csv(B + 'processed/scrna/bayesprism_ref/ref_genes.txt', header=None)[0].tolist()
gi = pd.Index(A.var_names).get_indexer(genes); assert (gi >= 0).all()
C = sp.csr_matrix(A.layers['counts'])[:, gi].astype(np.float64).tocsr()
obs = A.obs[['dataset', 'celltype']].astype(str).reset_index(drop=True)
DS = ['GSE155468', 'GSE166676', 'GSE224587', 'GSE237230']
ALPHA = {'control_like': dict(SMC=8, Fibroblast=3, Endothelial=1.5, Pericyte=1, Macrophage_Mono=1, T=0.8, B=0.3, NK=0.3, Plasma=0.2, DC=0.2, Neutrophil=0.2, Mast=0.2),
         'AAA_like': dict(SMC=2, Fibroblast=2, Endothelial=1, Pericyte=0.5, Macrophage_Mono=3, T=3, B=2, NK=1, Plasma=1, DC=0.5, Neutrophil=0.5, Mast=0.3)}
def waterfill(avail, total):
    alloc = {k: 0 for k in avail}; rem = total; open_ = [k for k in avail if avail[k] > 0]
    while rem > 0 and open_:
        share = max(rem // len(open_), 1)
        for k in sorted(open_):
            if rem == 0: break
            take = min(share, avail[k] - alloc[k], rem); alloc[k] += take; rem -= take
        open_ = [k for k in open_ if alloc[k] < avail[k]]
    return alloc
mix_cols, meta = [], []; NCELL = 1500
for D in DS:
    tr = obs.dataset != D
    # NNLS reference (pseudobulk CPM per type) from the 3 training datasets
    ref = {}
    for t in TYPES:
        ix = np.where(tr & (obs.celltype == t))[0]; s = np.asarray(C[ix].sum(0)).ravel(); ref[t] = s / s.sum() * 1e6
    pd.DataFrame(ref, index=genes).to_csv(OUT + f'nnls_ref_LODO_{D}.csv.gz')
    # BayesPrism single-cell reference subsample (<= 400 cells per type, water-filled across training datasets)
    sel = []
    for t in TYPES:
        sub = obs[tr & (obs.celltype == t)]; al = waterfill(sub.dataset.value_counts().to_dict(), min(400, len(sub)))
        for d, n in sorted(al.items()):
            idx = np.where(tr & (obs.celltype == t) & (obs.dataset == d))[0]; sel.extend(rng.choice(idx, n, replace=False).tolist())
    sel = np.sort(np.array(sel)); sio.mmwrite(OUT + f'bp_ref_LODO_{D}.mtx', C[sel]); obs.iloc[sel].to_csv(OUT + f'bp_ref_LODO_{D}_meta.csv', index=False)
    # mixtures from cells of D
    pools = {t: np.where((obs.dataset == D) & (obs.celltype == t))[0] for t in TYPES}
    for j in range(75):
        prof = 'control_like' if j < 38 else 'AAA_like'
        f = rng.dirichlet([ALPHA[prof][t] for t in TYPES]); n = rng.multinomial(NCELL, f)
        v = np.zeros(len(genes)); umi = {}
        for t, k in zip(TYPES, n):
            if k == 0: umi[t] = 0.0; continue
            ix = rng.choice(pools[t], k, replace=True); s = np.asarray(C[ix].sum(0)).ravel(); v += s; umi[t] = s.sum()
        mid = f'{D}_m{j:02d}'; mix_cols.append(v); tot = sum(umi.values())
        meta.append(dict(mixture=mid, heldout_dataset=D, profile=prof, n_cells=NCELL, **{f'cell_{t}': k / NCELL for t, k in zip(TYPES, n)},
                         **{f'umi_{t}': umi[t] / tot for t in TYPES}, **{f'unique_cells_available_{t}': len(pools[t]) for t in TYPES}))
M = sp.csr_matrix(np.column_stack(mix_cols)); sio.mmwrite(OUT + 'mixtures_counts_genes_x_mixtures.mtx', M)
pd.Series(genes).to_csv(OUT + 'genes.txt', index=False, header=False)
meta = pd.DataFrame(meta); meta.to_csv(OUT + 'mixtures_truth.csv', index=False)
IMM = ['Macrophage_Mono', 'T', 'B', 'Plasma', 'NK', 'DC', 'Neutrophil', 'Mast']
meta['cell_immune'] = meta[[f'cell_{t}' for t in IMM]].sum(1)
print(meta.groupby('profile')[['cell_SMC', 'cell_immune', 'umi_SMC']].describe().round(3).T)
print(M.shape)
