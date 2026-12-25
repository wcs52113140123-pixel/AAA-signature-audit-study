# 12a_bayesprism_reference.py — export the BayesPrism single-cell reference (run in env 'aaa-sc' before 12_bayesprism.R)
# 12 cell types (Epithelial_contaminant dropped); <=400 cells per type, allocated equally across datasets with
# unused quota redistributed to datasets that still have cells (water-filling); seed 20261205;
# genes in processed/scrna/genes_reference_absent.csv removed; raw counts from layers['counts'].
import os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp, scipy.io as sio
D = (__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/processed/scrna'); out = f"{D}/bayesprism_ref"; os.makedirs(out, exist_ok=True)
TYPES = ["B","DC","Endothelial","Fibroblast","Macrophage_Mono","Mast","NK","Neutrophil","Pericyte","Plasma","SMC","T"]
A = ad.read_h5ad(f"{D}/atlas_publication.h5ad", backed="r")
rng = np.random.default_rng(20261205)
obs = A.obs[['celltype','dataset','sample','condition']].copy()
obs['celltype'] = obs['celltype'].astype(str); obs['dataset'] = obs['dataset'].astype(str)

def waterfill(avail, total):
    alloc = {k: 0 for k in avail}; rem = total; open_ = [k for k in avail if avail[k] > 0]
    while rem > 0 and open_:
        share = max(rem // len(open_), 1)
        for k in sorted(open_):
            if rem == 0: break
            take = min(share, avail[k] - alloc[k], rem); alloc[k] += take; rem -= take
        open_ = [k for k in open_ if alloc[k] < avail[k]]
    return alloc

sel, rows = [], []
for t in TYPES:
    sub = obs[obs.celltype == t]; avail = sub.dataset.value_counts().to_dict()
    al = waterfill(avail, min(400, len(sub)))
    for d, n in sorted(al.items()):
        idx = np.where((obs.celltype == t) & (obs.dataset == d))[0]
        sel.extend(rng.choice(idx, n, replace=False).tolist()); rows.append((t, d, avail[d], n))
sel = np.sort(np.array(sel))
absent = set(pd.read_csv(f"{D}/genes_reference_absent.csv")['gene'])
keep_g = np.array([g not in absent for g in A.var_names])
Am = A[sel].to_memory()
C = sp.csr_matrix(Am.layers['counts'][:, keep_g])
sio.mmwrite(f"{out}/ref_counts_cells_x_genes.mtx", C)
pd.Series(np.array(A.var_names)[keep_g]).to_csv(f"{out}/ref_genes.txt", index=False, header=False)
m = obs.iloc[sel].copy(); m.insert(0, 'cell', m.index); m.to_csv(f"{out}/ref_cells_meta.csv", index=False)
pd.DataFrame(rows, columns=['celltype','dataset','available','sampled']).to_csv(f"{out}/ref_subsample_allocation.csv", index=False)
print(C.shape)  # (4800, 29383) in the run of 2026-12-05
