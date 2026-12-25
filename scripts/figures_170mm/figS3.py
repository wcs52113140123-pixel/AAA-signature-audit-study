"""Supplementary Fig. S3 (publication = dense publication layout with the publication palette; letters unchanged) — deconvolution validity detail.
a  bubble matrix of NNLS–BayesPrism Spearman rho (cell type x cohort) + side bars of the median rho
b  T/B/NK confusion heatmaps (three method x scale)
c  per held-out dataset: true vs estimated SMC and fibroblast fraction, eight small scatters
a  NNLS vs BayesPrism agreement in the bulk cohorts: Spearman rho per cell type x cohort (dot matrix)
b  analysis07 T-cell confusion: regression coefficients of estimated T / B / NK on the 12 true mRNA fractions
c  analysis07 per held-out dataset: true vs estimated SMC fraction (NNLS filled, BayesPrism open; counts scale)
"""
import sys, json
import numpy as np, pandas as pd
sys.path.insert(0, "fig_publication")
from plot_common import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap

setup()
R = ROOT; A = f"{R}/processed/audit"; A2 = f"{A}/phase2"; STEM = "figS3_composition_publication"
INK, AX = SEM["ink"], SEM["axis"]
CT = ["SMC", "Fibroblast", "Pericyte", "Endothelial", "Macrophage_Mono", "DC", "Neutrophil", "Mast", "T", "NK", "B", "Plasma"]
CTL = {"Macrophage_Mono": "Macro/Mono"}
CTCOL = {**STROMAL, **{("Macrophage_Mono" if k == "Macrophage/Mono" else k): v for k, v in IMMUNE.items()}}

ag = pd.read_csv(f"{A}/bayesprism_vs_nnls_agreement.csv")
ag = ag.drop_duplicates(["cohort", "celltype"])[["cohort", "celltype", "n_samples", "spearman_rho", "mean_bayesprism_all", "mean_nnls_all"]]
write_csv(ag, "figS3a_nnls_vs_bayesprism_agreement")
tc = pd.read_csv(f"{A2}/analysis07_tcell_confusion.csv")
tcs = tc[(tc.reference == "LODO") & tc.estimated.isin(["T", "B", "NK"])].copy()
write_csv(tcs, "figS3b_tcell_confusion_LODO")
mt = pd.read_csv(f"{A2}/analysis07_mixtures/mixtures_truth.csv").set_index("mixture")
en = pd.read_csv(f"{A2}/analysis07_mixtures/analysis07_nnls_estimates.csv"); eb = pd.read_csv(f"{A2}/analysis07_mixtures/analysis07_bayesprism_estimates.csv")
def get(e):
    e = e[(e.reference == "LODO") & (e.scale == "counts")].set_index("mixture")
    return pd.DataFrame({"dataset": mt.heldout_dataset, "true_SMC": mt.umi_SMC, "est_SMC": e.SMC.reindex(mt.index),
                         "est_Fibroblast": e.Fibroblast.reindex(mt.index), "true_Fibroblast": mt.umi_Fibroblast})
cn, cbp = get(en), get(eb); cn["method"] = "nnls"; cbp["method"] = "bayesprism"
write_csv(pd.concat([cn, cbp]).reset_index(), "figS3c_analysis07_smc_by_dataset")
acc = pd.read_csv(f"{A2}/analysis07_deconv_accuracy.csv")

from matplotlib.patches import Rectangle
H = 98
G = Grid(height_mm=H)
T1, T2 = 1.0, 59.0
SIGC = SEM["signature"]
med_rho = ag[ag.celltype.isin(CT)].groupby("celltype").spearman_rho.median()
# ---- a: bubble matrix + median side bars
G.slot("a", 2.0, T1, 86.0, 56.0, title="NNLS vs BayesPrism agreement")
axa = G.ax("a", 21.0, T1 + 8.5, 47.0, 34.5); axa.set_label("a_matrix")
coh = sorted(ag.cohort.unique())
for i, c in enumerate(coh):
    for j, t in enumerate(CT):
        r = ag[(ag.cohort == c) & (ag.celltype == t)]
        if r.empty or np.isnan(r.spearman_rho.iloc[0]):
            axa.plot(i, j, "x", ms=2.3, color="#BDBDBD"); continue
        rho = r.spearman_rho.iloc[0]; size = 2 + 30 * abs(rho)
        if rho >= 0: axa.scatter(i, j, s=size, color=SIGC, alpha=0.35 + 0.65 * rho, edgecolors="none")
        else: axa.scatter(i, j, s=size, facecolors="white", edgecolors=AX, linewidths=0.6)
axa.set_xticks(range(len(coh))); axa.set_xticklabels(coh, rotation=90, fontsize=5)
for tl in axa.get_xticklabels():
    if tl.get_text() in ("GSE57691", "GSE232911"): tl.set_color(SEM[tl.get_text()])
    if tl.get_text() == "GSE47472": tl.set_color(SEM["defect"])
axa.set_yticks(range(len(CT))); axa.set_yticklabels([CTL.get(t, t) for t in CT], fontsize=5)
for j, t in enumerate(CT):
    axa.scatter([-0.9], [j], marker="s", s=8, color=CTCOL[t], clip_on=False, edgecolors="none")
axa.tick_params(axis="y", pad=6); axa.tick_params(length=0)
axa.set_xlim(-0.55, len(coh) - 0.45); axa.set_ylim(len(CT) - 0.5, -0.5)
for sp in axa.spines.values(): sp.set_visible(False)
axs_ = G.ax("a", 70.0, T1 + 8.5, 15.0, 34.5); axs_.set_label("a_side")
yy = np.arange(len(CT))
axs_.barh(yy, [med_rho.get(t, np.nan) for t in CT], height=0.66, color=[CTCOL[t] for t in CT], lw=0)
for y_, t in zip(yy, CT):
    v = med_rho.get(t, np.nan); axs_.text(v + 0.03, y_, f"{v:.2f}", va="center", fontsize=5)
axs_.set_ylim(len(CT) - 0.5, -0.5); axs_.set_yticks([]); axs_.set_xlim(0, 1.25); axs_.set_xticks([0, 0.5, 1])
axs_.spines["left"].set_visible(False); axs_.set_xlabel("median ρ", labelpad=1, fontsize=5.5); axs_.tick_params(axis="x", labelsize=5)
# key row (top of slot)
axk = G.ax("a", 21.0, T1 + 5.0, 64.0, 2.6); axk.axis("off"); axk.set_xlim(0, 64); axk.set_ylim(0, 1); axk.set_label("a_key")
kx = 0.0
for v in [0.25, 0.5, 1.0]:
    axk.scatter([kx + 1.0], [0.5], s=2 + 30 * v, color=SIGC, alpha=0.35 + 0.65 * v, edgecolors="none")
    axk.text(kx + 2.4, 0.5, f"{v:g}", fontsize=5, va="center"); kx += 7.0
axk.scatter([kx + 1.0], [0.5], s=2 + 30 * 0.5, facecolors="white", edgecolors=AX, linewidths=0.6); axk.text(kx + 2.4, 0.5, "−0.5", fontsize=5, va="center"); kx += 9.0
axk.plot(kx + 1.0, 0.5, "x", ms=2.3, color="#BDBDBD"); axk.text(kx + 2.4, 0.5, "n.e.", fontsize=5, va="center")
axk.text(-0.8, 0.5, "ρ", fontsize=5.5, va="center", ha="right", fontstyle="italic")

# ---- b: T-cell confusion heatmaps
cmap = LinearSegmentedColormap.from_list("sigramp", PAL["continuous"]["sequential_signature"])
combos = [("nnls", "counts", "NNLS"), ("bayesprism", "counts", "BP counts"), ("bayesprism", "array_like", "BP array")]
G.slot("b", 91.0, T1, 87.0, 56.0, title="T, B and NK estimates vs truth")
bax = []; hh = 9.6
for k, (m, sc, lab) in enumerate(combos):
    ax = G.ax("b", 104.0, T1 + 5.5 + k * (hh + 1.4), 67.0, hh); ax.set_label(f"b{k}"); bax.append(ax)
    d = tcs[(tcs.method == m) & (tcs.scale == sc)].set_index("estimated").loc[["T", "B", "NK"]]
    M = d[[f"beta_true_{t}" for t in CT]].values
    ax.imshow(np.clip(M, 0, 1.4), cmap=cmap, vmin=0, vmax=1.4, aspect="auto")
    for (yi, xi), v in np.ndenumerate(M):
        ax.text(xi, yi, f"{v:.2f}".replace("0.", ".").replace("-.", "−."), ha="center", va="center", fontsize=5,
                color="white" if v > 0.7 else INK)
    ax.set_yticks(range(3)); ax.set_yticklabels(["T", "B", "NK"], fontsize=5)
    ax.set_xticks(range(len(CT)))
    if k < 2: ax.set_xticklabels([])
    else:
        ax.set_xticklabels([CTL.get(t, t) for t in CT], rotation=90, fontsize=5)
        for xi, t in enumerate(CT):
            ax.scatter([xi], [2.95], marker="s", s=8, color=CTCOL[t], clip_on=False, edgecolors="none")
        ax.tick_params(axis="x", pad=5)
    ax.tick_params(length=0)
    for sp in ax.spines.values(): sp.set_visible(False)
    ax.text(1.015, 0.5, lab, transform=ax.transAxes, rotation=270, va="center", ha="left", fontsize=5, color=INK)
bax[0].text(-0.13, 1.0, "estimated", transform=bax[0].transAxes, ha="center", va="bottom", fontsize=5, color=AX)
bax[-1].set_xlabel("True mRNA fraction (regression coefficient)", labelpad=1, fontsize=5.5)
axbcb = G.ax("b", 93.0, T1 + 44.0, 9.0, 1.3); axbcb.set_label("b_cbar")
axbcb.imshow(np.linspace(0, 1.4, 256).reshape(1, -1), cmap=cmap, aspect="auto", extent=[0, 1.4, 0, 1])
axbcb.set_yticks([]); axbcb.set_xticks([0, 1.4]); axbcb.set_xticklabels(["0", "1.4"], fontsize=5); axbcb.tick_params(length=1, pad=0.8)
for sp in axbcb.spines.values(): sp.set_linewidth(0.4)
axbcb.text(0.5, 1.6, "coef.", transform=axbcb.transAxes, ha="center", va="bottom", fontsize=5, color=AX)

# ---- c: eight small scatters (dataset x {SMC, fibroblast})
dsets = ["GSE155468", "GSE166676", "GSE224587", "GSE237230"]
G.slot("c", 2.0, T2, 176.0, 38.0, title="Truth vs estimate by held-out dataset", cx=95.0)
pw = 17.2; gin, gout = 2.2, 5.6; x0c = 12.0
cax = []
for i, dset in enumerate(dsets):
    for jj, (comp, colr) in enumerate([("SMC", SEM["stromal"]), ("Fibroblast", STROMAL["Fibroblast"])]):
        x_ = x0c + i * (2 * pw + gin + gout) + jj * (pw + gin)
        ax = G.ax("c", x_, T2 + 10.0, pw, 20.0); ax.set_label(f"c{i}{jj}"); cax.append(ax)
        for d, fill in [(cn, True), (cbp, False)]:
            s_ = d[d.dataset == dset]
            ax.scatter(s_[f"true_{comp}"], s_[f"est_{comp}"], s=3, facecolors=colr if fill else "none", edgecolors=colr, linewidths=0.45, alpha=0.8)
        ax.plot([0, 0.8], [0, 0.8], color=AX, lw=0.5, ls=(0, (3, 1.5)))
        ax.set_xlim(0, 0.8); ax.set_ylim(0, 0.8); ax.set_xticks([0, 0.4, 0.8]); ax.set_yticks([0, 0.4, 0.8])
        ax.set_xticklabels(["0", ".4", ".8"], fontsize=5); ax.set_yticklabels(["0", ".4", ".8"], fontsize=5)
        if i > 0 or jj > 0: ax.set_yticklabels([])
        txt = []
        for m, lab in [("nnls", "N"), ("bayesprism", "BP")]:
            a = acc[(acc.method == m) & (acc.reference == "LODO") & (acc.scale == "counts") & (acc.split == dset) & (acc.truth == "umi") & (acc.celltype == comp)]
            if len(a): txt.append(f"{lab} {a.pearson.iloc[0]:.2f}")
        ax.text(0.04 if comp == "SMC" else 0.97, 0.97 if comp == "SMC" else 0.04, "\n".join(txt), transform=ax.transAxes, va="top" if comp == "SMC" else "bottom",
                ha="left" if comp == "SMC" else "right", fontsize=5, linespacing=1.15, zorder=6,
                bbox=dict(boxstyle="square,pad=0.1", fc="white", ec="none", alpha=0.85))
        ax.set_title("SMC" if comp == "SMC" else "Fibroblast", fontsize=5.5, pad=1.5, color=shade(colr, 0.1))
    xm = x0c + i * (2 * pw + gin + gout)
    axg = G.ax("c", xm, T2 + 4.3, 2 * pw + gin, 2.4); axg.axis("off"); axg.set_xlim(0, 1); axg.set_ylim(0, 1); axg.set_label(f"c_grp{i}")
    axg.text(0.5, 0.75, dset, ha="center", va="center", fontsize=5.5); axg.plot([0.02, 0.98], [0.0, 0.0], color=INK, lw=0.5)
cax[0].set_ylabel("Estimated", labelpad=1)
axcx = G.ax("c", x0c, T2 + 34.0, 4 * (2 * pw + gin + gout) - gout, 2.5); axcx.axis("off"); axcx.set_label("c_xlab")
axcx.text(0.45, 0.5, "True mRNA fraction (same cell type; r, Pearson)", ha="center", va="center", fontsize=5.5, transform=axcx.transAxes)
axcx.scatter([0.86], [0.5], s=4, facecolors=AX, edgecolors=AX, linewidths=0.45); axcx.text(0.866, 0.5, "NNLS (N)", fontsize=5, va="center")
axcx.scatter([0.93], [0.5], s=4, facecolors="none", edgecolors=AX, linewidths=0.45); axcx.text(0.936, 0.5, "BayesPrism (BP)", fontsize=5, va="center")
axcx.set_xlim(0, 1); axcx.set_ylim(0, 1)

save(G, STEM)
ids = [f"c{i}{jj}" for i in range(4) for jj in range(2)]
rep = run_audits(G, STEM, rows=[["a", "b"]], cols=[["a", "c"]], align_axes=cax, align_ids=ids, align_row_groups=[ids],
                 exemptions=[{"panels": ids, "checks": ["horizontal-gutter"], "reason": "pairs (SMC, fibroblast) per dataset separated by a wider gutter"}])
json.dump({"median_rho_by_celltype": med_rho.to_dict()}, open(f"{OUT}/{STEM}.numbers.json", "w"), indent=1)
