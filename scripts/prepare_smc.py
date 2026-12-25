"""Reconstruction aid. Requires the author-verified symbol to Ensembl map.
This script cannot recover the original cell order or prove the historical sample size.
"""
from pathlib import Path
import sys,scanpy as sc,pandas as pd,numpy as np
from scipy import sparse
p=Path("processed/scfm")
p.mkdir(exist_ok=True,parents=True)
f=p/"smc_counts_for_geneformer.h5ad"
for target in (f,p/"eligible_cells.csv"):
 if target.exists():raise FileExistsError(target)
atlas=sc.read_h5ad("processed/scrna/atlas_publication.h5ad")
z=atlas.obs
case=(z.condition=="AAA") & z.dataset.isin(["GSE237230","GSE166676","GSE224587"])
ctrl=(z.condition=="Control_ascending") & (z.dataset=="GSE155468")
a=atlas[(case|ctrl)&(z.celltype=="SMC")].copy()
assert a.obs_names.is_unique
a.obs["state"]=np.where(a.obs.condition=="AAA","AAA","Control")
n=a.obs.dataset.value_counts().to_dict()
assert all(n.get(k)==v for k,v in {"GSE237230":427,"GSE166676":176,"GSE224587":47,"GSE155468":3326}.items()),n
a.X=sparse.csr_matrix(a.layers["counts"])
assert np.all(a.X.data>=0) and np.allclose(a.X.data,np.round(a.X.data))
a.obs["n_counts"]=np.asarray(a.X.sum(axis=1)).ravel()
mp=pd.read_csv(sys.argv[1],dtype=str).set_index("symbol",verify_integrity=True).ensembl_id
a.var["ensembl_id"]=mp.reindex(a.var_names)
a=a[:,a.var.ensembl_id.notna()].copy()
assert a.n_vars>0 and a.var.ensembl_id.is_unique and a.var.ensembl_id.str.fullmatch("ENSG[0-9]+").all()
if (np.asarray(a.X.sum(axis=1)).ravel()<=0).any():raise ValueError("Empty cell after gene mapping")
a.obs[["dataset","sample","region","state","n_counts"]].to_csv(p/"eligible_cells.csv")
a.write_h5ad(f,compression="gzip")
