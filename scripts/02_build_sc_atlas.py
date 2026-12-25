"""02_build_sc_atlas.py — human aortic single-cell reference (AAA + non-aneurysmal controls).

Inputs: raw/scrna/{GSE166676,GSE237230,GSE224587,GSE155468}
Outputs (processed/scrna/):
  atlas.h5ad              QC'd, harmony-integrated, annotated atlas (raw counts kept in .layers['counts'])
  celltype_reference_initial.csv  initial profiles only, before harmonisation and cell relabelling
  composition_by_sample.csv
  qc_summary.csv
"""
import glob, gzip, os, re, sys
import numpy as np, pandas as pd, scanpy as sc, anndata as ad, scipy.sparse as sp

D = (__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '')
RAW = f"{D}/raw/scrna"; OUT = f"{D}/processed/scrna"; os.makedirs(OUT, exist_ok=True)
sc.settings.verbosity = 1
# Compatibility shim: recent scikit-learn returns scipy sparse *arrays* (csr_array), while scanpy 1.11's
# neighbor code calls .getnnz() (csr_matrix only). Convert before scanpy inspects the KNN graph.
import scanpy.neighbors._common as _snc
_orig_shortcut = _snc._ind_dist_shortcut
def _ind_dist_shortcut_compat(d):
    return _orig_shortcut(sp.csr_matrix(d))
_snc._ind_dist_shortcut = _ind_dist_shortcut_compat
_orig_get = _snc._get_indices_distances_from_sparse_matrix
def _get_compat(d, n_neighbors):
    i, dist = _orig_get(sp.csr_matrix(d), n_neighbors)
    return np.ascontiguousarray(i), np.ascontiguousarray(dist, dtype=np.float32)
_snc._get_indices_distances_from_sparse_matrix = _get_compat
import scanpy.neighbors as _sn
if hasattr(_sn, "_get_indices_distances_from_sparse_matrix"): _sn._get_indices_distances_from_sparse_matrix = _get_compat
rng_seed = 20261205

def read_10x_prefix(prefix):
    """prefix = path up to and including the sample stem (files: <stem>[._]matrix.mtx.gz etc.)."""
    def pick(*cands):
        for c in cands:
            hits = glob.glob(prefix + c)
            if hits: return hits[0]
        raise FileNotFoundError(prefix + str(cands))
    m = sc.read_mtx(pick("_matrix.mtx.gz", ".matrix.mtx.gz")).X.T.tocsr()
    feat = pd.read_csv(pick("_features.tsv.gz", ".genes.tsv.gz", "_genes.tsv.gz"), sep="\t", header=None)
    bc = pd.read_csv(pick("_barcodes.tsv.gz", ".barcodes.tsv.gz"), sep="\t", header=None)[0].values
    sym = feat[1].values if feat.shape[1] > 1 else feat[0].values
    a = ad.AnnData(X=m, obs=pd.DataFrame(index=bc), var=pd.DataFrame(index=sym))
    a.var_names_make_unique()
    return a

samples = []
# GSE166676: AAA 4 / non-aneurysmal control 2 (infrarenal)
meta166 = {"AAA20190226Tissue": "AAA", "AAA20190524Tissue": "AAA", "AAA20190524TissueNina": "AAA",
           "AAA20190617Tissue": "AAA", "AAA20190703Tissue": "Control", "AAA20191127": "Control"}
for stem in sorted({re.sub(r"\.(barcodes|genes|matrix).*$", "", os.path.basename(f)) for f in glob.glob(f"{RAW}/GSE166676/*")}):
    samples.append(("GSE166676", stem, os.path.join(RAW, "GSE166676", stem)))
for stem in sorted({re.sub(r"_(barcodes|features|matrix).*$", "", os.path.basename(f)) for f in glob.glob(f"{RAW}/GSE237230/*")}):
    samples.append(("GSE237230", stem, os.path.join(RAW, "GSE237230", stem)))
for stem in sorted({re.sub(r"_(barcodes|features|matrix).*$", "", os.path.basename(f)) for f in glob.glob(f"{RAW}/GSE224587/*")}):
    samples.append(("GSE224587", stem, os.path.join(RAW, "GSE224587", stem)))

adatas = []
for gse, stem, pref in samples:
    a = read_10x_prefix(pref)
    a.obs["dataset"] = gse; a.obs["sample"] = stem
    adatas.append(a); print(gse, stem, a.shape, flush=True)
for f in sorted(glob.glob(f"{RAW}/GSE155468/*.txt.gz")):
    stem = os.path.basename(f).replace(".txt.gz", "")
    df = pd.read_csv(f, sep="\t", index_col=0)
    a = ad.AnnData(X=sp.csr_matrix(df.values.T.astype(np.float32)), obs=pd.DataFrame(index=df.columns), var=pd.DataFrame(index=df.index))
    a.var_names_make_unique(); a.obs["dataset"] = "GSE155468"; a.obs["sample"] = stem
    adatas.append(a); print("GSE155468", stem, a.shape, flush=True)

# --- condition / donor metadata ---
def condition(row):
    d, s = row["dataset"], row["sample"]
    if d == "GSE166676":
        key = s.split("_", 1)[1] if "_" in s else s
        return meta166.get(key, "unknown")
    if d in ("GSE237230", "GSE224587"): return "AAA"
    if d == "GSE155468": return "Control_ascending" if "Con" in s else "ATAA"
    return "unknown"

for a in adatas:
    a.obs_names = [f"{a.obs['sample'].iloc[0]}:{b}" for b in a.obs_names]
    a.obs["condition"] = a.obs.apply(condition, axis=1)
    a.obs["region"] = "ascending" if a.obs["dataset"].iloc[0] == "GSE155468" else "infrarenal"

# GSE155468 per-sample tables list only genes detected in that sample, and the 10x feature sets differ by
# Cell Ranger reference; an inner join keeps ~10.6k genes. Use an outer join (absent gene = 0 counts),
# then keep genes detected in >= 10 cells overall.
adata = ad.concat(adatas, join="outer", fill_value=0, merge="same"); adata.obs_names_make_unique()
adata.X = sp.csr_matrix(adata.X)
print("concatenated:", adata.shape, "shared genes", adata.n_vars, flush=True)

# --- QC ---
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
pre = adata.obs.groupby("sample").size()
adata = adata[(adata.obs.n_genes_by_counts >= 200) & (adata.obs.n_genes_by_counts <= 7000) & (adata.obs.pct_counts_mt < 20)].copy()
sc.pp.filter_genes(adata, min_cells=10)
adata.layers["counts"] = adata.X.copy()
# standalone scrublet per sample (scanpy's built-in wrapper is incompatible with the installed scipy sparse API)
import scrublet as scr
adata.obs["doublet_score"] = np.nan; adata.obs["predicted_doublet"] = False
for s_ in adata.obs["sample"].unique():
    ix = np.where(adata.obs["sample"].values == s_)[0]
    if len(ix) < 100: continue
    Xs = sp.csr_matrix(adata.X[ix])
    try:
        scrub = scr.Scrublet(Xs, expected_doublet_rate=0.06, random_state=rng_seed)
        ds, pdbl = scrub.scrub_doublets(min_counts=2, min_cells=3, n_prin_comps=min(30, len(ix) - 1), verbose=False)
        adata.obs.iloc[ix, adata.obs.columns.get_loc("doublet_score")] = ds
        adata.obs.iloc[ix, adata.obs.columns.get_loc("predicted_doublet")] = (pdbl if pdbl is not None else np.zeros(len(ix), bool))
    except Exception as e:
        print("scrublet failed for", s_, e, flush=True)
post_qc = adata.obs.groupby("sample").size(); dbl = adata.obs.groupby("sample")["predicted_doublet"].sum()
adata = adata[~adata.obs["predicted_doublet"].astype(bool)].copy()
qc = pd.DataFrame({"cells_raw": pre, "cells_after_qc": post_qc, "doublets_removed": dbl, "cells_final": adata.obs.groupby("sample").size()})
qc.to_csv(f"{OUT}/qc_summary.csv"); print(qc, flush=True)

# --- normalise, integrate, cluster ---
sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=3000, batch_key="sample", flavor="seurat")
ad_hvg = adata[:, adata.var.highly_variable].copy(); sc.pp.scale(ad_hvg, max_value=10)
sc.tl.pca(ad_hvg, n_comps=50, random_state=rng_seed); adata.obsm["X_pca"] = ad_hvg.obsm["X_pca"]
import harmonypy
ho = harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs[["sample"]], "sample", max_iter_harmony=20, random_state=rng_seed)
Z = np.asarray(ho.Z_corr); Z = Z if Z.shape[0] == adata.n_obs else Z.T   # orientation differs across harmonypy versions
adata.obsm["X_pca_harmony"] = np.ascontiguousarray(Z, dtype=np.float32)
adata.write_h5ad(f"{OUT}/atlas_checkpoint_harmony.h5ad")
sc.pp.neighbors(adata, use_rep="X_pca_harmony", n_neighbors=20, random_state=rng_seed)
sc.tl.leiden(adata, resolution=1.0, random_state=rng_seed, flavor="igraph", n_iterations=2, directed=False)
sc.tl.umap(adata, random_state=rng_seed)

# --- marker-based annotation of major types ---
markers = {
    "SMC": ["ACTA2", "MYH11", "CNN1", "TAGLN", "MYOCD"],
    "Fibroblast": ["DCN", "LUM", "PDGFRA", "COL1A1", "FBLN1"],
    "Endothelial": ["PECAM1", "VWF", "CDH5", "CLDN5"],
    "Pericyte": ["RGS5", "KCNJ8", "PDGFRB", "HIGD1B"],
    "Macrophage_Mono": ["CD68", "CD14", "LYZ", "C1QA", "C1QB", "FCGR3A"],
    "DC": ["CD1C", "FCER1A", "CLEC10A", "LAMP3"],
    "T": ["CD3D", "CD3E", "CD2", "IL7R"],
    "NK": ["NKG7", "GNLY", "KLRD1"],
    "B": ["MS4A1", "CD79A", "CD19"],
    "Plasma": ["MZB1", "JCHAIN", "IGHG1", "SDC1"],
    "Mast": ["TPSAB1", "CPA3", "KIT"],
    "Neutrophil": ["S100A8", "S100A9", "FCGR3B", "CSF3R"],
}
for k, g in markers.items():
    g = [x for x in g if x in adata.var_names]
    sc.tl.score_genes(adata, g, score_name=f"score_{k}", random_state=rng_seed)
sc_cols = [f"score_{k}" for k in markers]
cl = adata.obs.groupby("leiden")[sc_cols].mean()
z = (cl - cl.mean()) / cl.std()
lab = z.idxmax(axis=1).str.replace("score_", "")
adata.obs["celltype"] = adata.obs["leiden"].map(lab).astype("category")
z.assign(label=lab).to_csv(f"{OUT}/cluster_marker_scores.csv")

# --- outputs ---
comp = pd.crosstab(adata.obs["sample"], adata.obs["celltype"], normalize="index")
comp = comp.join(adata.obs.groupby("sample")[["dataset", "condition", "region"]].first())
comp.to_csv(f"{OUT}/composition_by_sample.csv")
ref = pd.DataFrame({ct: np.asarray(adata[adata.obs.celltype == ct].layers["counts"].mean(axis=0)).ravel() for ct in adata.obs.celltype.cat.categories}, index=adata.var_names)
ref = ref / ref.sum(axis=0) * 1e6   # CPM-scaled mean raw counts per cell type
ref.to_csv(f"{OUT}/celltype_reference_initial.csv")
adata.write_h5ad(f"{OUT}/atlas.h5ad", compression="gzip")
print("cells per type:\n", adata.obs.celltype.value_counts().to_string(), flush=True)
print("DONE", adata.shape, flush=True)
