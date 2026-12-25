"""foundation_data.py - data and shared panels for the Fig. 6 panels.
All numbers computed from: processed/scfm/{isp_stats,isp_stats_unharmonized}/smc_delete_goal_shift.csv, smc_counts_for_geneformer.h5ad,
smc_de_cell_wilcoxon_AAA_vs_ascCtrl.csv, smc_de_pseudobulk_limma_AAA_vs_ascCtrl.csv; processed/genetics/{h5_fm_benchmark.csv,
gene_genetic_support.csv, phase2/genetic_symbol_harmonisation.csv}. Styling: panels_common (publication palette)."""
import json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import h5py
import numpy as np, pandas as pd
import scipy.sparse as sps
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, Normalize
from matplotlib.patches import Rectangle
from scipy.stats import spearmanr
from panels_common import *

setup()
S = ROOT + "processed/scfm/"; G = ROOT + "processed/genetics/"
# extra colormaps (built only from palette colours) registered with the palette audit
CMAP_BASE = LinearSegmentedColormap.from_list("base_ramp", ["#FFFFFF", "#D4B9E8", "#7A5195", "#4B2C83"])
CMAP_AUC = LinearSegmentedColormap.from_list("auc_div", [SEM["immune"], "#FFFFFF", SEM["signature"]])
CMAP_SMC = LinearSegmentedColormap.from_list("smc_ramp", ["#FFFFFF", "#FAC369", SEM["smc"], "#B7470B"])
ALLOWED_CMAPS.update({"base_ramp", "auc_div", "smc_ramp"})

g3 = pd.read_csv(S + "isp_stats/smc_delete_goal_shift.csv"); unharmonised = pd.read_csv(S + "isp_stats_unharmonized/smc_delete_goal_shift.csv")
g3["pct"] = g3.Shift_to_goal_end.rank(pct=True) * 100
g3["x"] = g3.Shift_to_goal_end * 1e4; g3["y"] = -np.log10(g3.Goal_end_FDR)
h5 = pd.read_csv(G + "h5_fm_benchmark.csv")
with h5py.File(S + "smc_counts_for_geneformer.h5ad", "r") as f:
    ob = f["obs"]
    def col(name):
        x = ob[name]
        if isinstance(x, h5py.Group): return x["categories"][:].astype(str)[x["codes"][:]]
        return x[:].astype(str)
    state = col("state"); dset = col("dataset")
    vi = f["var"].attrs.get("_index", "_index"); var_ = f["var"][vi][:].astype(str); X = f["X"]
    Mx = sps.csr_matrix((X["data"][:], X["indices"][:], X["indptr"][:]), shape=tuple(X.attrs["shape"]))
n_start = int((state == "AAA").sum()); n_goal = int((state == "Control").sum())
start_ds = sorted(set(dset[state == "AAA"])); goal_ds = sorted(set(dset[state == "Control"]))
Mx = Mx[np.where(state == "AAA")[0]].astype(np.float64); rs_ = np.asarray(Mx.sum(1)).ravel()
Mx = sps.diags(1e4 / rs_) @ Mx; Mx.data = np.log1p(Mx.data)      # normalize_total(1e4) + log1p, as scripts/09_fm_benchmark.py
mexp = pd.Series(np.asarray(Mx.mean(0)).ravel(), index=var_)
gs = pd.read_csv(G + "gene_genetic_support.csv", low_memory=False); hm = pd.read_csv(G + "phase2/genetic_symbol_harmonisation.csv")
Gx = gs.merge(hm[["symbol", "entrez", "symbol_harmonised"]], on=["symbol", "entrez"], how="left"); Gx["sym_h"] = Gx.symbol_harmonised.fillna(Gx.symbol)
strict = set(Gx[Gx.support_tier == "strict"].sym_h); inter = set(Gx[Gx.support_tier.isin(["strict", "intermediate"])].sym_h)
CONTR = ["MYH11", "CNN1", "ACTA2", "TAGLN", "LMOD1"]; INFL = ["IL6", "CD68", "KLF4"]   # pre-specified (scripts/12_fig3to5.py)
wil = pd.read_csv(S + "smc_de_cell_wilcoxon_AAA_vs_ascCtrl.csv").drop_duplicates("names").set_index("names")
pbk = pd.read_csv(S + "smc_de_pseudobulk_limma_AAA_vs_ascCtrl.csv").set_index("gene")
GXs = Gx.drop_duplicates("sym_h").set_index("sym_h")

def ordinal(x):
    n = int(round(x)); suf = "th" if 10 <= n % 100 <= 20 else {1: "st", 2: "nd", 3: "rd"}.get(n % 10, "th")
    return f"{n}{suf}"
def pf(p): return f"{p:.2g}" if p < 0.1 else f"{p:.2f}"

# ---------------------------------------------------------------- per-gene metric table (all ranked genes), percentile = higher is stronger
T = g3.drop_duplicates("Gene_name").set_index("Gene_name")
MET = pd.DataFrame(index=T.index)
MET["Geneformer |shift|"] = T.Shift_to_goal_end.abs(); MET["Geneformer \u2212log10 FDR"] = T.y
MET["DE |score|"] = wil.scores.reindex(T.index).abs().fillna(0); MET["Pseudobulk |t|"] = pbk.t.reindex(T.index).abs().fillna(0)
MET["Detection"] = T.N_Detections; MET["Mean expression"] = mexp.reindex(T.index).fillna(0)
PCT = MET.rank(pct=True) * 100
mag = GXs[["magma_p_aaagen", "magma_p_finngen"]].dropna(how="all")
mpct = (-np.log10(mag)).rank(pct=True) * 100
PCT["AAAgen MAGMA"] = mpct.magma_p_aaagen.reindex(T.index); PCT["FinnGen MAGMA"] = mpct.magma_p_finngen.reindex(T.index)
MET["AAAgen MAGMA"] = -np.log10(GXs.magma_p_aaagen.reindex(T.index)); MET["FinnGen MAGMA"] = -np.log10(GXs.magma_p_finngen.reindex(T.index))
COLGRP = [("Geneformer", ["Geneformer |shift|", "Geneformer \u2212log10 FDR"], CMAP_SIG),
          ("Expression baselines", ["DE |score|", "Pseudobulk |t|", "Detection", "Mean expression"], CMAP_BASE),
          ("Genetics", ["AAAgen MAGMA", "FinnGen MAGMA"], CMAP_GEN)]
TOP5 = list(g3.sort_values("Shift_to_goal_end").Gene_name.head(5))
STRICT_R = list(g3[g3.Gene_name.isin(strict)].sort_values("pct").Gene_name)
ROWS = [("Top Geneformer", TOP5, SEM["signature"]), ("SMC identity", sorted(CONTR, key=lambda g: T.loc[g, "pct"]), SEM["smc"]),
        ("Inflammatory", sorted(INFL, key=lambda g: T.loc[g, "pct"]), SEM["immune"]), ("Strict genetic", STRICT_R, SEM["gen_strict"])]
INTER_R = [g for g in T.index if g in inter]

SETS = [("Contractile SMC", g3[g3.Gene_name.isin(CONTR)], SEM["smc"]), ("Inflammatory", g3[g3.Gene_name.isin(INFL)], SEM["immune"]),
        ("Strict genetic", g3[g3.Gene_name.isin(strict)], SEM["gen_strict"]), ("Intermediate + strict", g3[g3.Gene_name.isin(inter)], SEM["gen_intermediate"])]
MEDS = {nm: q_.pct.median() for nm, q_, _ in SETS}

# ---------------------------------------------------------------- unharmonised vs harmonised
m23 = g3.merge(unharmonised, on="Ensembl_ID", suffixes=("", "_unharmonised"))
RHO = spearmanr(m23.Shift_to_goal_end, m23.Shift_to_goal_end_unharmonised).statistic; NOV = len(m23)
r3 = m23.Shift_to_goal_end.rank(method="first").values; r2 = m23.Shift_to_goal_end_unharmonised.rank(method="first").values
KS = np.unique(np.round(np.logspace(1, np.log10(NOV), 60)).astype(int))
OV = np.array([np.sum((r3 <= k) & (r2 <= k)) / k for k in KS]); RND = KS / NOV
OVREF = {k: float(np.sum((r3 <= k) & (r2 <= k)) / k) for k in [100, 1000]}

RL_ = [("ISP_abs", "Geneformer |shift|"), ("ISP_signed", "Geneformer shift"), ("ISP_neglog10p", "Geneformer \u2212log10 P"),
       ("DE_abs", "DE |score|"), ("DE_up", "DE up in AAA"), ("PB_abs", "Pseudobulk |t|"), ("Detection", "Detection rate"), ("Mean_expr", "Mean expression")]
GOLDS = [("strict", "Strict"), ("intermediate_or_strict", "Int. + strict"), ("any_tier", "Any tier")]
NPOS = {t: int(h5[h5.gold == t].n_pos.iloc[0]) for t, _ in GOLDS}
def auc(t, k): return float(h5[(h5.gold == t) & (h5.ranker == k)].auroc.iloc[0])
def pv(t, k): return float(h5[(h5.gold == t) & (h5.ranker == k)].p_vs_random.iloc[0])
ISP = h5[h5.ranker.str.startswith("ISP")]
AUC_TITLE = f"Geneformer AUROC {ISP.auroc.min():.2f}\u2013{ISP.auroc.max():.2f}: near chance"

# ---------------------------------------------------------------- shared panels
def panel_auc_tiles(cv, fig, x, top, w, h, tile_w=8.0, label_w=24.0, show_cb=True):
    """AUROC tile heatmap (methods x gene sets), diverging at 0.5, values printed; stored benchmark values."""
    ax = cv.rect(x + label_w, top, tile_w * len(GOLDS), h)
    norm = TwoSlopeNorm(vmin=0.30, vcenter=0.5, vmax=0.70)
    for i, (k, lab) in enumerate(RL_):
        yrow = len(RL_) - 1 - i + (0.35 if i < 3 else 0)
        for j, (t, tl) in enumerate(GOLDS):
            v = auc(t, k); rc = Rectangle((j, yrow), 0.94, 0.9, fc=CMAP_AUC(norm(v)), ec="none"); rc.set_gid("cmap:auc_div"); ax.add_patch(rc)
            star = "*" if pv(t, k) < 0.05 else ""
            ax.text(j + 0.47, yrow + 0.45, f"{v:.2f}{star}", ha="center", va="center", fontsize=5.2,
                    color="white" if abs(v - 0.5) > 0.11 else SEM["ink"])
        ax.text(-0.15, yrow + 0.45, lab, ha="right", va="center", fontsize=5.6, color=SEM["signature"] if i < 3 else SEM["ink"])
    for j, (t, tl) in enumerate(GOLDS):
        ax.text(j + 0.47, len(RL_) + 0.5, f"{tl}\n({NPOS[t]})", ha="center", va="bottom", fontsize=5.4, linespacing=1.3)
    ax.set_xlim(0, len(GOLDS)); ax.set_ylim(-0.05, len(RL_) + 0.4); ax.axis("off")
    if show_cb:
        cax = cv.rect(x + label_w + tile_w * len(GOLDS) + 2.0, top + h * 0.25, 1.3, h * 0.6)
        from matplotlib.cm import ScalarMappable
        cb = fig.colorbar(ScalarMappable(norm=norm, cmap=CMAP_AUC), cax=cax); cb.outline.set_linewidth(0.3)
        cb.set_ticks([0.3, 0.5, 0.7]); cb.ax.tick_params(labelsize=5.2, length=1.2, pad=0.8); cb.ax.set_title("AUROC", fontsize=5.2, pad=5)
    return ax

def panel_overlap(cv, x, top, w, h, fs_lab=6.0):
    ax = cv.rect(x, top, w, h)
    ax.fill_between(KS, RND, OV, color=SEM["signature"], alpha=0.30, lw=0, zorder=1)
    ax.fill_between(KS, 0, RND, color=SEM["null_band"], alpha=0.6, lw=0, zorder=1)
    ax.plot(KS, OV, color=SEM["signature"], lw=1.4, zorder=3)
    ax.plot(KS, RND, color=SEM["null_q95"], lw=0.7, ls=(0, (3, 2)), zorder=2)
    for k in [100, 1000]:
        ax.scatter([k], [OVREF[k]], s=16, c=SEM["signature"], edgecolors="black", linewidths=0.4, zorder=4)
        ax.text(k, OVREF[k] + 0.08, f"{OVREF[k]*100:.0f}%", fontsize=5.6, ha="center", va="bottom")
    ax.set_xscale("log"); ax.set_xlim(10, NOV); ax.set_ylim(0, 1.0); ax.set_yticks([0, 0.5, 1.0]); ax.set_yticklabels(["0", "50", "100"])
    ax.set_xticks([10, 100, 1000, 10000]); ax.set_xticklabels(["10", "100", "1,000", "10,000"])
    ax.set_xlabel("Top-k genes", labelpad=1); ax.set_ylabel("Shared (%)", labelpad=1)
    ax.text(13, 0.95, f"\u03c1 = {RHO:.2f}, n = {NOV:,}", fontsize=fs_lab, va="top", ha="left")
    ax.text(60, 0.05, "random", fontsize=5.4, color=SEM["axis"], ha="center", va="bottom")
    return ax

def common_numbers():
    p_ = lambda g: float(T.loc[g, "pct"])
    return dict(MYH11_pct=p_("MYH11"), CNN1_pct=p_("CNN1"), isp_auroc_min=float(ISP.auroc.min()), isp_auroc_max=float(ISP.auroc.max()), rho=float(RHO),
                n_overlap=NOV, n_genes=len(g3), n_start=n_start, n_goal=n_goal, strict_in_ranking=len(STRICT_R),
                strict_median_pct=MEDS["Strict genetic"], inter_median_pct=MEDS["Intermediate + strict"], contractile_median_pct=MEDS["Contractile SMC"],
                inflammatory_median_pct=MEDS["Inflammatory"], n_inter_ranked=len(INTER_R), n_pos_strict=NPOS["strict"], n_pos_inter=NPOS["intermediate_or_strict"],
                n_universe=int(h5.n_universe.iloc[0]), top100_shared=OVREF[100], top1000_shared=OVREF[1000], n_fdr05=int((g3.Goal_end_FDR < 0.05).sum()),
                n_strict_fdr05=int((g3[g3.Gene_name.isin(strict)].Goal_end_FDR < 0.05).sum()), top5=TOP5)
EXPECT = dict(MYH11_pct=1.2, CNN1_pct=2.2, isp_auroc_min=0.36, isp_auroc_max=0.52, rho=0.60, n_overlap=12397, n_genes=12611, n_start=650, n_goal=3326,
              strict_in_ranking=9, strict_median_pct=43, inter_median_pct=54, contractile_median_pct=13, inflammatory_median_pct=84, n_inter_ranked=132)
def check(num):
    mism = []
    for k, v in EXPECT.items():
        dec = len(repr(v).split(".")[1]) if "." in repr(v) else 0
        if round(num[k], dec) != round(v, dec): mism.append(f"{k}: data {num[k]} vs manuscript {v}")
    return mism
DESIGN = (f"In silico deletion design: deletion results came from 400 of {n_start} eligible AAA SMCs (start state; infrarenal; {', '.join(start_ds)}) "
          f"with Geneformer V2-104M, and the shift of the cell embedding toward a reference embedding from a pool of {n_goal:,} non-aneurysmal SMCs ({goal_ds[0]}, ascending aorta; goal state) "
          f"was compared with random-gene deletions (FDR). GSE166676 controls were excluded because of epithelial contamination (Fig. 5g). Rank percentile: rank of the shift among "
          f"all {len(g3):,} genes from most negative (0; deletion moves cells away from the control state) to most positive (100).")
