"""Check optional single-cell inputs without writing data. Run from the repository root."""
from pathlib import Path
import argparse,hashlib,sys
p=argparse.ArgumentParser()
p.add_argument("--check",choices=("atlas","ipf","smc"))
p.add_argument("--ipf",type=Path,default=Path("ipf/GSE136831_pseudobulk.npz"))
opts=p.parse_args()
folder=Path("processed/scrna")
sf=Path("processed/scfm")
atlas=folder/"atlas_publication.h5ad"
ref=folder/"celltype_reference.csv"
absent=folder/"genes_reference_absent.csv"
sym=folder/"symbol_harmonization_map.csv"
smc=sf/"smc_counts_for_geneformer.h5ad"
files={"atlas":[atlas,ref,absent,sym],"ipf":[opts.ipf],"smc":[smc],
       "DE":[sf/"smc_de_cell_wilcoxon_AAA_vs_ascCtrl.csv",sf/"smc_de_pseudobulk_limma_AAA_vs_ascCtrl.csv"]}
def require(ok,reason):
    if not ok:raise ValueError(reason)
missing=[]
for group,paths in files.items():
    if opts.check and group!=opts.check:continue
    for path in paths:
        if not path.is_file():
            print("MISSING",group,path);missing.append(path);continue
        h=hashlib.sha256()
        with path.open("rb") as f:
            for chunk in iter(lambda:f.read(2**20),b""):h.update(chunk)
        print(h.hexdigest(),path)
if not opts.check:sys.exit(0)
if missing:sys.exit("Missing inputs. See docs/atlas_inputs.md")
import numpy as np
if opts.check=="ipf":
    with np.load(opts.ipf,allow_pickle=False) as z:
        k,n,s,P=(z[q] for q in ("k","n","sym","P"))
        require(k.ndim==n.ndim==s.ndim==1 and len(k)==len(n) and P.shape==(len(s),len(k)),"NPZ dimensions")
        require(all(len(x.split("|"))==3 for x in k.astype(str)),"Expected disease|donor|celltype")
        require(np.all(np.isfinite(P)) and np.min(P)>=0 and np.min(n)>0,"Invalid pseudobulk data")
    print("IPF input structure verified")
else:
    import anndata as ad,pandas as pd
    a=ad.read_h5ad(atlas if opts.check=="atlas" else smc,backed="r")
    obs=a.obs
    require(a.obs_names.is_unique and a.var_names.is_unique,"Duplicate cell or gene indices")
    if opts.check=="atlas":
        ct=set("B DC Endothelial Fibroblast Macrophage_Mono Mast NK Neutrophil Pericyte Plasma SMC T".split())
        require({"sample","region","condition","celltype","dataset"}<=set(obs),"Incomplete annotation")
        require("counts" in a.layers and a.layers["counts"].shape==a.shape,"Missing count layer")
        require(set(obs.celltype.dropna())==ct|{"Epithelial_contaminant"} and obs.celltype.notna().all(),"Cell labels")
        epi=obs.celltype=="Epithelial_contaminant"
        require(len(obs)==142790 and epi.sum()==2691,"Check atlas stage and epithelial labels")
        r=pd.read_csv(ref,index_col=0)
        require(set(r)==ct and r.index.is_unique and r.index.isin(a.var_names).all(),"Reference labels")
        require(np.isfinite(r.to_numpy()).all() and r.min().min()>=0,"Reference expression")
        markers=set()
        lr=np.log2(1+r)
        for t in ct:
            fc=lr[t]-lr.drop(columns=t).max(axis=1)
            markers.update(fc[(fc>1)&(r[t]>20)].nlargest(50).index)
        require(len(markers)==580,"Recheck marker panel against script 06")
        drop=pd.read_csv(absent)["gene"]
        require(drop.is_unique and len(drop)==1412 and (~a.var_names.isin(drop)).sum()==29383,"Reference gene coverage")
        h=pd.read_csv(sym)
        require({"merged_into_existing","status"}<=set(h) and h.merged_into_existing.sum()==865,"Symbol harmonisation")
        case=obs[(obs.celltype=="SMC") & (obs.condition=="AAA") & obs.dataset.isin(["GSE237230","GSE166676","GSE224587"])]
        ctrl=obs[(obs.celltype=="SMC") & (obs.condition=="Control_ascending") & (obs.dataset=="GSE155468")]
    else:
        require({"state","dataset","region","n_counts"}<=set(obs) and "ensembl_id" in a.var,"Geneformer inputs")
        case=obs[obs.state=="AAA"];ctrl=obs[obs.state=="Control"]
        require(len(obs)==len(case)+len(ctrl) and a.var.ensembl_id.is_unique,"States or genes")
    require(len(case)==650 and len(ctrl)==3326 and set(ctrl.dataset)=={"GSE155468"},"SMC pools")
    for ds,n in {"GSE237230":427,"GSE166676":176,"GSE224587":47}.items():
        require((case.dataset==ds).sum()==n,ds)
    a.file.close()
    print("Checked candidate pools only. Distinct contributing cells must be counted from result shards.")
