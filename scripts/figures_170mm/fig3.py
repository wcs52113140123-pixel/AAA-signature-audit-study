"""Fig. 3 (primary panel panel b) — A stromal (contractile) loss vs immune gain composition axis is a strong baseline for AAA signatures.
Tight mosaic (180 x ~158 mm):
  a  cartoon (donor vs AAA wall, vector icons) + per-sample NNLS composition ternaries (two cohorts) + immune-fraction
     box + jitter per group
  b  AAA vs donor AUC: jittered matched-null medians and signature AUCs (box), composition predictors with DeLong 95% CI
  c  residual advantage of published signatures over matched random sets (slope chart)
  d  pseudo-bulk validation (analysis07, LODO, counts): four hexbins of true vs estimated SMC / immune fraction
  e  per-dataset AUC preservation heatmap with column-mean bars and an SMC-source annotation strip
  f  limitation: AAA vs AOD in GSE57691 — all 38 signature AUCs, null medians and composition predictors (encoding as b)
Numbers read from processed/audit and processed/audit/phase2 tables. Run: python fig_publication/fig3_composition_publication.py
"""
import sys, json
import numpy as np, pandas as pd
sys.path.insert(0, "fig_publication")
from plot_common import *
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, FancyArrowPatch, Rectangle
from matplotlib.colors import LinearSegmentedColormap, LogNorm, Normalize
from scipy.stats import gaussian_kde

setup()
A = f"{ROOT}/processed/audit"; A2 = f"{A}/phase2"; STEM = "fig3_composition_publication"
INK, AX = SEM["ink"], SEM["axis"]; SIGC = SEM["signature"]
IMM_COLS = ["B", "DC", "Macrophage_Mono", "Mast", "NK", "Neutrophil", "Plasma", "T"]
STR_COLS = ["SMC", "Fibroblast", "Pericyte", "Endothelial"]
rng = np.random.default_rng(7)

# ------------------------------------------------------------------ data
nn = pd.read_csv(f"{ROOT}/processed/deconv_nnls_props.csv")
nn = nn[nn.cohort.isin(["GSE57691", "GSE232911"])].copy()
assert np.allclose(nn[IMM_COLS].sum(1), nn.immune)
nn["other_stromal"] = nn[["Fibroblast", "Pericyte", "Endothelial"]].sum(1)
assert np.allclose(nn.SMC + nn.other_stromal + nn.immune, 1.0, atol=1e-6)
gl = {"Control": "Donor", "AOD": "AOD", "AAA": "AAA"}
write_src(nn[["cohort", "sample", "group", "SMC", "other_stromal", "immune"] + STR_COLS], "fig3a_nnls_ternary_per_sample")
cats = [("GSE57691", "Control"), ("GSE57691", "AOD"), ("GSE57691", "AAA"), ("GSE232911", "Control"), ("GSE232911", "AAA")]
ga = pd.DataFrame([{"cohort": c, "group": g, "n": int(((nn.cohort == c) & (nn.group == g)).sum()),
                    "median_immune": nn[(nn.cohort == c) & (nn.group == g)].immune.median(),
                    "mean_SMC": nn[(nn.cohort == c) & (nn.group == g)].SMC.mean(),
                    "mean_other_stromal": nn[(nn.cohort == c) & (nn.group == g)].other_stromal.mean(),
                    "mean_immune": nn[(nn.cohort == c) & (nn.group == g)].immune.mean()} for c, g in cats])
write_src(ga, "fig3a_group_summary")
cb = pd.read_csv(f"{A2}/composition_balance_auc.csv")
loco = pd.read_csv(f"{A}/audit_primary_loco.csv")
ps = pd.read_csv(f"{A}/per_signature_primary_summary.csv").set_index("sig_id")
sig = loco[loco.heldout.isin(["GSE57691", "GSE232911"]) & loco.external & loco.auc.notna()].copy()
sig["replicates"] = sig.sig_id.map(ps.replicates).fillna(False).astype(bool)
write_src(sig[["heldout", "sig_id", "auc", "null_median", "null_q95", "replicates"]], "fig3b_signature_auc_external")
bal = cb[cb.predictor.isin(["low_stromal_minus_immune", "low_SMC (reference)"])].copy()
write_src(bal, "fig3b_f_composition_auc_delong")
k3 = pd.read_csv(f"{A2}/analysis03_residual_auc_published_vs_random.csv")
k3 = k3[k3.marker_removal == "none"].copy(); write_src(k3, "fig3c_residual_auc_published_minus_random")
acc = pd.read_csv(f"{A2}/analysis07_deconv_accuracy.csv")
mt = pd.read_csv(f"{A2}/analysis07_mixtures/mixtures_truth.csv")
est_n = pd.read_csv(f"{A2}/analysis07_mixtures/analysis07_nnls_estimates.csv")
est_b = pd.read_csv(f"{A2}/analysis07_mixtures/analysis07_bayesprism_estimates.csv")
def mix_table(est, scale="counts"):
    e = est[(est.reference == "LODO") & (est.scale == scale)].set_index("mixture")
    t = mt.set_index("mixture")
    out = pd.DataFrame({"heldout_dataset": t.heldout_dataset, "profile": t.profile,
                        "true_SMC_umi": t.umi_SMC, "true_immune_umi": t[[f"umi_{c}" for c in IMM_COLS]].sum(1)})
    out["est_SMC"] = e.SMC.reindex(out.index); out["est_immune"] = e[IMM_COLS].sum(1).reindex(out.index)
    return out.reset_index()
mixN, mixB = mix_table(est_n), mix_table(est_b)
mixN["method"], mixB["method"] = "nnls", "bayesprism"
write_src(pd.concat([mixN, mixB]), "fig3d_analysis07_truth_vs_estimate_LODO_counts")
ap = pd.read_csv(f"{A2}/analysis07_deconv_auc_preservation.csv")
ap = ap[(ap.reference == "LODO") & (ap.split != "pooled")].copy()
write_src(ap, "fig3e_analysis07_auc_preservation_LODO_by_dataset")
aod = pd.read_csv(f"{A2}/analysis06_signatures_aaa_vs_aod.csv")
aod = aod[(aod.task == "AAA_vs_AOD") & aod.external].copy()
aods = pd.read_csv(f"{A2}/analysis06_signatures_aaa_vs_aod_summary.csv").set_index("task").loc["AAA_vs_AOD"]
write_src(aod, "fig3f_signatures_aaa_vs_aod")


# ------------------------------------------------------------------ figure
H = 154
G = Grid(height_mm=H)
T1, T2, T3 = 1.0, 62.0, 108.0
GRPSTYLE = {"Control": dict(f=None), "AOD": dict(f=0.55), "AAA": dict(f=0.0)}
def gface(c, g):
    f = GRPSTYLE[g]["f"]
    return "white" if f is None else (SEM[c] if f == 0 else tint(SEM[c], f))
FIB = STROMAL["Fibroblast"]

# ================= a: cartoon + ternaries + immune fraction =================
G.slot("a", 2.0, T1, 67.0, 59.0, title="Stromal loss, immune gain")
SQ3 = np.sqrt(3) / 2
def tern_frame(ax):
    ax.set_xlim(-0.13, 1.13); ax.set_ylim(-0.15, SQ3 + 0.07); ax.set_aspect("equal"); ax.axis("off")
    ax.add_patch(Polygon([[0, 0], [1, 0], [0.5, SQ3]], closed=True, fc="none", ec=INK, lw=0.5, zorder=1))
    for v in (0.2, 0.4, 0.6, 0.8):
        for (a1, b1, c1), (a2, b2, c2) in [((v, 1 - v, 0), (v, 0, 1 - v)), ((1 - v, v, 0), (0, v, 1 - v)), ((1 - v, 0, v), (0, 1 - v, v))]:
            x1, y1 = tern_xy(a1, b1, c1); x2, y2 = tern_xy(a2, b2, c2)
            ax.plot([x1, x2], [y1, y2], color="#E6E6E6", lw=0.3, zorder=0)
    for v in (0.5,):
        x, y = tern_xy(1 - v, 0, v); ax.text(x - 0.03, y, f"{v:.1f}", ha="right", va="center", fontsize=5, color=SEM["immune"])
        x, y = tern_xy(v, 1 - v, 0); ax.text(x, y - 0.035, f"{v:.1f}", ha="center", va="top", fontsize=5, color=SEM["stromal"])
        x, y = tern_xy(0, v, 1 - v); ax.text(x + 0.03, y, f"{v:.1f}", ha="left", va="center", fontsize=5, color=FIB)
    ax.text(0.0, -0.05, "SMC", ha="center", va="top", fontsize=5.5, color=SEM["stromal"], fontweight="bold")
    ax.text(1.0, -0.05, "other\nstromal", ha="center", va="top", fontsize=5.5, color=FIB, fontweight="bold", linespacing=1.2)
    ax.text(0.5, SQ3 + 0.03, "immune", ha="center", va="bottom", fontsize=5.5, color=SEM["immune"], fontweight="bold")
for k_, coh in enumerate(["GSE57691", "GSE232911"]):
    axt = G.ax("a", 2.0 + k_ * 33.0, T1 + 5.0, 32.0, 28.5); axt.set_label(f"a_tern_{coh}")
    tern_frame(axt)
    d = nn[nn.cohort == coh]
    for g in ["Control", "AOD", "AAA"]:
        dd = d[d.group == g]
        if not len(dd): continue
        x, y = tern_xy(dd.SMC, dd.other_stromal, dd.immune); big = len(dd) > 100
        axt.scatter(x, y, s=3.5 if not big else 2.2, marker=MARKER[coh], facecolors=gface(coh, g), edgecolors=SEM[coh],
                    linewidths=0.4, alpha=0.85 if not big else 0.5, zorder=2 if g == "AAA" else 3)
    cen = {}
    for g in ["Control", "AOD", "AAA"]:
        r = ga[(ga.cohort == coh) & (ga.group == g)]
        if not len(r): continue
        r = r.iloc[0]; cen[g] = tern_xy(r.mean_SMC, r.mean_other_stromal, r.mean_immune)
        axt.plot(*cen[g], marker="*", ms=6.5, mfc=gface(coh, g), mec=INK, mew=0.5, zorder=6)
    axt.add_patch(FancyArrowPatch(cen["Control"], cen["AAA"], arrowstyle="-|>", mutation_scale=6, lw=0.9, color=INK, shrinkA=3, shrinkB=3, zorder=5))
    axt.text(-0.12, SQ3 * 0.93, coh, ha="left", va="center", fontsize=6, color=SEM[coh], fontweight="bold")
# group key (compact, inside panel)
axk = G.ax("a", 4.0, T1 + 35.4, 63.0, 2.6); axk.axis("off"); axk.set_xlim(0, 63); axk.set_ylim(0, 1); axk.set_label("a_key")
kx = 0.0
for g, lab in [("Control", "donor"), ("AOD", "AOD"), ("AAA", "AAA")]:
    axk.scatter([kx + 1.0], [0.5], s=9, marker="o", facecolors=gface("GSE57691", g), edgecolors=SEM["GSE57691"], linewidths=0.5)
    axk.scatter([kx + 3.0], [0.5], s=9, marker="s", facecolors=gface("GSE232911", g), edgecolors=SEM["GSE232911"], linewidths=0.5)
    axk.text(kx + 4.6, 0.5, lab, fontsize=5, va="center"); kx += 12.5
axk.plot(kx + 1.0, 0.5, marker="*", ms=5.5, mfc="white", mec=INK, mew=0.5); axk.text(kx + 2.8, 0.5, "group mean", fontsize=5, va="center")
# immune fraction: box + jitter, horizontal rows
cats = [("GSE57691", "Control"), ("GSE57691", "AOD"), ("GSE57691", "AAA"), ("GSE232911", "Control"), ("GSE232911", "AAA")]
gl = {"Control": "Donor", "AOD": "AOD", "AAA": "AAA"}
axr = G.ax("a", 20.0, T1 + 39.5, 46.0, 13.5); axr.set_label("a_box")
ys = np.arange(len(cats))[::-1] * 1.0
for y, (c, g) in zip(ys, cats):
    v = nn[(nn.cohort == c) & (nn.group == g)].immune.values
    q1, med, q3 = np.percentile(v, [25, 50, 75])
    axr.add_patch(Rectangle((q1, y - 0.33), q3 - q1, 0.66, fc=tint(SEM[c], 0.75), ec=SEM[c], lw=0.5, zorder=1))
    axr.plot([med, med], [y - 0.33, y + 0.33], color=INK, lw=0.9, zorder=4)
    jit = rng.uniform(-0.3, 0.3, len(v))
    axr.scatter(v, y + jit, s=1.6 if len(v) > 100 else 2.6, marker=MARKER[c], facecolors=gface(c, g), edgecolors=SEM[c],
                linewidths=0.3, alpha=0.55 if len(v) > 100 else 0.9, zorder=3)
    axr.text(-0.02, y, gl[g], ha="right", va="center", fontsize=5, color=INK)
for c, ys_ in [("GSE57691", ys[:3]), ("GSE232911", ys[3:])]:
    axr.plot([-0.235, -0.235], [ys_.min() - 0.35, ys_.max() + 0.35], color=SEM[c], lw=0.8, clip_on=False)
axr.set_xlim(0, 1); axr.set_ylim(-0.55, ys.max() + 0.5); axr.set_yticks([]); axr.spines["left"].set_visible(False)
axr.set_xticks([0, 0.5, 1]); axr.set_xlabel("Immune fraction", labelpad=0.5)

# ================= b: AAA vs donor AUC — jitter + box, predictors with CI =================
ROWS = [("low_stromal_minus_immune", "nnls", "D", True, SEM["immune"], "N"),
        ("low_stromal_minus_immune", "bayesprism", "D", False, SEM["immune"], "BP"),
        ("low_SMC (reference)", "nnls", "o", True, SEM["stromal"], "N"),
        ("low_SMC (reference)", "bayesprism", "o", False, SEM["stromal"], "BP")]
PX = [0.0, 1.0, 2.2, 3.15, 4.1, 5.05]
S_PT = [6, 11, 6.0]
def strip_block(ax, x0, null_v, sig_v, sig_hi, preds, show_med=True, lab_vals=False):
    """x0: first column. null_v/sig_v jittered with box; preds: list of (auc, lo, hi, marker, filled, colour)."""
    for xi, v, col in [(x0 + PX[0], null_v, SEM["null"]), (x0 + PX[1], sig_v, None)]:
        q1, med, q3 = np.percentile(v, [25, 50, 75])
        ax.add_patch(Rectangle((xi - 0.36, q1), 0.72, q3 - q1, fc="none", ec=INK, lw=0.5, zorder=4))
        ax.plot([xi - 0.36, xi + 0.36], [med, med], color=INK, lw=1.0, zorder=5)
        jit = rng.uniform(-0.34, 0.34, len(v))
        if col is not None:
            ax.scatter(xi + jit, v, s=S_PT[0], color=tint(col, 0.2), edgecolors="none", alpha=0.8, zorder=2)
        else:
            hi = np.asarray(sig_hi, bool)
            ax.scatter((xi + jit)[~hi], np.asarray(v)[~hi], s=S_PT[0], color=SEM["nonrep"], edgecolors="none", zorder=2)
            ax.scatter((xi + jit)[hi], np.asarray(v)[hi], s=S_PT[1], color=SIGC, edgecolors=INK, linewidths=0.3, zorder=3)
        if show_med and col is None:
            ax.text(xi + 0.40, med, f"{med:.3f}", ha="left", va="center", fontsize=5.5, color=INK, fontweight="bold", zorder=6,
                    bbox=dict(boxstyle="square,pad=0.08", fc="white", ec="none", alpha=0.85))
    for j, (auc, lo, hi, mk, fill, colr) in enumerate(preds):
        xi = x0 + PX[2 + j]
        ax.plot([xi, xi], [lo, hi], color=colr, lw=1.0, ls="-" if fill else (0, (2, 1)), zorder=3)
        if lab_vals: ax.text(xi, max(hi, auc + 0.03) + 0.008, f"{auc:.3f}", ha="center", va="bottom", fontsize=5.5, color=colr, fontweight="bold" if mk == "D" else "normal", zorder=6)
        ax.plot(xi, auc, mk, ms=S_PT[2], mfc=colr if fill else "white", mec=INK if fill else colr, mew=0.4 if fill else 0.9, zorder=4)
BEATS = {}
tasks = {"GSE57691": "GSE57691_AAA_vs_donor", "GSE232911": "GSE232911_AAA_vs_donor"}
G.slot("b", 70.0, T1, 107.0, 53.0, title="Composition balance beats most published signatures")
axb = G.ax("b", 80.0, T1 + 9.5, 98.0, 40.0); axb.set_label("b_strip")
xt, xl = [], []
for i, c in enumerate(["GSE57691", "GSE232911"]):
    x0 = i * 6.3
    d = sig[sig.heldout == c]
    preds = []
    for pred, meth, mk, fill, colr, lab in ROWS:
        r = cb[(cb.method == meth) & (cb.task == tasks[c]) & (cb.predictor == pred)].iloc[0]
        preds.append((r.auc, r.ci_lo, r.ci_hi, mk, fill, colr))
    strip_block(axb, x0, d.null_median.values, d.auc.values, d.replicates.values, preds, lab_vals=True)
    nb = int((d.auc.values < preds[0][0]).sum()); nq = int(d.replicates.values.astype(bool).sum())
    axb.text(x0 + 3.65, 0.36, f"balance (N) > {nb}/{len(d)}\nsignatures", ha="center", va="center", fontsize=6, color=SEM["immune"], fontweight="bold", linespacing=1.15)
    BEATS[c] = {"n_below_balance_nnls": nb, "n": int(len(d))}
    xt += list(x0 + np.array(PX)); xl += ["null", "sig."] + [r[-1] for r in ROWS]
    axb.text(x0 + 2.3, 1.115, f"{c}  ({len(d)} signatures)", ha="center", va="bottom", fontsize=6, color=SEM[c], fontweight="bold")
    axb.plot([x0 - 0.4, x0 + 5.45], [1.105, 1.105], color=SEM[c], lw=0.7, clip_on=False)
axb.axhline(0.5, color=SEM["q95"], lw=0.6, ls=(0, (3, 1.5)), zorder=0)
axb.set_xlim(-0.5, 11.95); axb.set_ylim(0.2, 1.1); axb.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])
axb.set_xticks(xt); axb.set_xticklabels(xl, rotation=0, fontsize=5.5); axb.tick_params(axis="x", length=0, pad=1.5)
def group_labels(ax, x0s, y=-0.115, fs=5.5):
    tr = matplotlib.transforms.blended_transform_factory(ax.transData, ax.transAxes)
    for x0 in x0s:
        for (a_, b_), lab, colr in [((PX[2], PX[3]), "balance", SEM["immune"]), ((PX[4], PX[5]), "low SMC", SEM["stromal"])]:
            ax.plot([x0 + a_ - 0.25, x0 + b_ + 0.25], [y + 0.008, y + 0.008], color=colr, lw=0.6, transform=tr, clip_on=False)
            ax.text(x0 + (a_ + b_) / 2, y, lab, ha="center", va="top", fontsize=fs, color=colr, transform=tr)
group_labels(axb, [0.0, 6.3], y=-0.092)
axb.set_ylabel("AUC, AAA vs donor")

# ================= c: residual advantage slope chart =================
G.slot("c", 2.0, T2, 40.0, 39.0, title="Residual +0.07")
axc = G.ax("c", 11.0, T2 + 6.0, 30.0, 30.5)
rows_c = [("GSE57691", "nnls"), ("GSE57691", "bayesprism"), ("GSE232911", "nnls"), ("GSE232911", "bayesprism")]
xoff = {("GSE57691", "nnls"): -0.09, ("GSE57691", "bayesprism"): -0.03, ("GSE232911", "nnls"): 0.03, ("GSE232911", "bayesprism"): 0.09}
lab_r = []
for c, m in rows_c:
    r0 = k3[(k3.heldout == c) & (k3.method == m) & (k3.metric == "auc")].iloc[0]
    r1 = k3[(k3.heldout == c) & (k3.method == m) & (k3.metric == "auc_resid_smc")].iloc[0]
    fill = m == "nnls"; ls_ = "-" if fill else (0, (2, 1)); dx = xoff[(c, m)]
    axc.plot([0 + dx, 1 + dx], [r0.mean_diff, r1.mean_diff], color=SEM[c], lw=0.9, ls=ls_, zorder=2)
    for xx, r in [(0 + dx, r0), (1 + dx, r1)]:
        axc.plot([xx, xx], [r.ci_lo, r.ci_hi], color=SEM[c], lw=0.6, ls=ls_, zorder=2)
        axc.plot(xx, r.mean_diff, MARKER[c], ms=3.0, mfc=SEM[c] if fill else "white", mec=INK if fill else SEM[c], mew=0.4 if fill else 0.8, zorder=3)
    lab_r.append((c, m, r1))
axc.axhline(0, color=SEM["q95"], lw=0.6, ls=(0, (3, 1.5)))
axc.set_xlim(-0.3, 1.75); axc.set_xticks([0, 1]); axc.set_xticklabels(["raw", "resid."], fontsize=5.5)
axc.set_ylim(-0.01, 0.2); axc.set_yticks([0, 0.1, 0.2]); axc.set_ylabel("ΔAUC vs random sets")
for c, m, r1 in lab_r:
    if m == "nnls":
        axc.text(1.18, r1.mean_diff + (0.012 if c == "GSE232911" else -0.012), f"{r1.mean_diff:+.3f}", ha="left", va="center", fontsize=5.5,
                 color=SEM[c], fontweight="bold")

# ================= d: analysis07 hexbins =================
G.slot("d", 45.0, T2, 133.0, 39.0, title="Immune recovered, SMC under-estimated")
pw_ = 20.5; DX0 = {0: 52.0, 1: 81.0, 2: 117.5, 3: 146.5}
specs = [(ci, mi, comp, meth) for ci, comp in enumerate(["SMC", "immune"]) for mi, meth in enumerate(["nnls", "bayesprism"])]
def _hexmax(comp, meth):
    mix = mixN if meth == "nnls" else mixB; lim = 1.0 if comp == "immune" else 0.8
    f_ = plt.figure(); a_ = f_.add_subplot(); hb_ = a_.hexbin(mix[f"true_{comp}_umi"], mix[f"est_{comp}"], gridsize=11, extent=(0, lim, 0, lim), mincnt=1)
    m_ = hb_.get_array().max(); plt.close(f_); return m_
HMAX = max(_hexmax(c_, m_) for _, _, c_, m_ in specs); hnorm = LogNorm(1, HMAX)
cmaps_d = {}; dax = []
for ci, mi, comp, meth in specs:
    x0 = DX0[ci * 2 + mi]
    ax = G.ax("d", x0, T2 + 8.0, pw_, pw_ + 1.5); ax.set_label(f"d_{comp}_{meth}"); dax.append(ax)
    axm = G.ax("d", x0 + pw_ + 0.5, T2 + 8.0, 2.6, pw_ + 1.5); axm.set_label(f"d_{comp}_{meth}_marg"); axm.axis("off")
    mix = mixN if meth == "nnls" else mixB
    colr = SEM["stromal"] if comp == "SMC" else SEM["immune"]
    cmap = LinearSegmentedColormap.from_list(comp, [tint(colr, 0.85), tint(colr, 0.45), colr, shade(colr, 0.45)]); cmaps_d[comp] = cmap
    tcol, ecol = f"true_{comp}_umi", f"est_{comp}"; lim = 1.0 if comp == "immune" else 0.8
    ax.hexbin(mix[tcol], mix[ecol], gridsize=11, extent=(0, lim, 0, lim), cmap=cmap, norm=hnorm, mincnt=1, lw=0.25, edgecolors="white")
    ax.plot([0, lim], [0, lim], color=AX, lw=0.5, ls=(0, (3, 1.5)), zorder=3)
    a = acc[(acc.method == meth) & (acc.reference == "LODO") & (acc.scale == "counts") & (acc.split == "pooled")
            & (acc.truth == "umi") & (acc.celltype == comp)].iloc[0]
    if comp == "SMC":
        ax.text(0.04, 0.97, f"r = {a.pearson:.2f}\nbias {a.bias:+.2f}", transform=ax.transAxes, va="top", ha="left", fontsize=5, color=INK, linespacing=1.15)
    else:
        ax.text(0.97, 0.03, f"r = {a.pearson:.2f}\nbias {a.bias:+.2f}", transform=ax.transAxes, va="bottom", ha="right", fontsize=5, color=INK, linespacing=1.15)
    ax.set_xlim(-0.05 * lim, lim * 1.03); ax.set_ylim(-0.05 * lim, lim * 1.03)
    for sp in ("left", "bottom"): ax.spines[sp].set_bounds(0, lim)
    ax.set_xticks([0, lim / 2, lim]); ax.set_yticks([0, lim / 2, lim])
    ax.set_xticklabels([f"{v:g}" for v in [0, lim / 2, lim]], fontsize=5); ax.set_yticklabels([f"{v:g}" for v in [0, lim / 2, lim]], fontsize=5)
    if mi == 1: ax.set_yticklabels([])
    ax.set_title(f"{comp}, {'NNLS' if meth == 'nnls' else 'BayesPrism'}", fontsize=5.5, color=shade(colr, 0.1), pad=1.5, loc="center")
    gg = np.linspace(0, lim, 200); kd = gaussian_kde(mix[ecol])(gg)
    axm.fill_betweenx(gg, 0, kd, color=tint(colr, 0.55) if meth == "nnls" else "white", ec=colr, lw=0.5)
    axm.set_ylim(-0.05 * lim, lim * 1.03); axm.set_xlim(0, kd.max() * 1.05)
    if ci == 0 and mi == 0: ax.set_ylabel("Estimated", labelpad=1)
    ax.set_xlabel("True fraction", labelpad=0.5, fontsize=5.5)
for k_, comp in enumerate(["SMC", "immune"]):
    axcbd = G.ax("d", DX0[2 * k_] + 30.0, T2 + 39.0, 16.0, 1.4); axcbd.set_label(f"d_cbar_{comp}")
    axcbd.imshow(np.linspace(0, 1, 256).reshape(1, -1), cmap=cmaps_d[comp], aspect="auto", extent=[0, 1, 0, 1])
    axcbd.set_yticks([]); axcbd.set_xticks([0, np.log(10) / np.log(HMAX), 1]); axcbd.set_xticklabels(["1", "10", f"{int(HMAX)}"], fontsize=5)
    axcbd.tick_params(length=1.2, pad=0.8)
    for sp in axcbd.spines.values(): sp.set_linewidth(0.4)
    axcbd.text(-0.06, 0.5, "mixtures", transform=axcbd.transAxes, ha="right", va="center", fontsize=5, color=AX)

# ================= e: preservation heatmap + column-mean bars + SMC-source strip =================
G.slot("e", 2.0, T3, 104.0, 40.0, title="Balance preserved, SMC not")
dsets = ["GSE155468", "GSE166676", "GSE224587", "GSE237230"]
combos = [("nnls", "counts"), ("nnls", "array_like"), ("bayesprism", "counts"), ("bayesprism", "array_like")]
cols_e = [("auc_lowSMC_est", m, sc) for m, sc in combos] + [("auc_lowStromal_est", m, sc) for m, sc in combos] + \
         [("auc_lowSMC_true_umi", "nnls", "counts"), ("auc_lowStromal_true_umi", "nnls", "counts")]
Z = np.array([[ap[(ap.method == m) & (ap.scale == sc) & (ap.split == d_)].iloc[0][col] for col, m, sc in cols_e] for d_ in dsets])
write_src(pd.DataFrame(Z, index=dsets, columns=[f"{c}|{m}|{s}" for c, m, s in cols_e]).reset_index().rename(columns={"index": "dataset"}), "fig3e_heatmap_matrix")
xpos = np.array([0, 1, 2, 3, 4.4, 5.4, 6.4, 7.4, 8.8, 9.8])
EXL, EW_ = 27.0, 77.0
axe_top = G.ax("e", EXL, T3 + 9.0, EW_, 6.0); axe_top.set_label("e_colmean")
axe = G.ax("e", EXL, T3 + 16.0, EW_, 16.5); axe.set_label("e_heat")
axe_side = G.ax("e", EXL - 2.4, T3 + 16.0, 1.6, 16.5); axe_side.set_label("e_side")
cm_e = plt.get_cmap("magma_r"); nrm = Normalize(0.4, 1.0)
for i in range(Z.shape[0]):
    for j in range(Z.shape[1]):
        cc_ = to_hex(cm_e(nrm(Z[i, j]))).upper(); ALLOWED.add(cc_)
        axe.add_patch(Rectangle((xpos[j] - 0.48, i - 0.46), 0.96, 0.92, fc=cc_, ec="none"))
        axe.text(xpos[j], i, f"{Z[i, j]:.2f}", ha="center", va="center", fontsize=5, color="white" if nrm(Z[i, j]) > 0.55 else INK)
axe.set_xlim(-0.6, xpos[-1] + 0.6); axe.set_ylim(len(dsets) - 0.5, -0.5)
axe.set_yticks([]); axe.set_xticks(xpos); axe.set_xticklabels(["N cnt", "N arr", "BP cnt", "BP arr"] * 2 + ["SMC", "bal."], fontsize=5, rotation=90)
axe.tick_params(length=0, pad=1.2)
for sp in axe.spines.values(): sp.set_visible(False)
cm_mean = Z.mean(0)
grp_col = [SEM["stromal"]] * 4 + [SEM["immune"]] * 4 + ["#595959"] * 2
axe_top.bar(xpos, cm_mean, width=0.8, color=[tint(c_, 0.35) for c_ in grp_col], lw=0)
axe_top.set_xlim(-0.6, xpos[-1] + 0.6); axe_top.set_ylim(0.4, 1.0); axe_top.set_yticks([0.5, 1.0]); axe_top.set_xticks([])
axe_top.spines["bottom"].set_visible(False); axe_top.set_ylabel("mean", fontsize=5, labelpad=1); axe_top.tick_params(axis="y", labelsize=5)
for x0_, x1_, lab, colr in [(0, 3, "estimated low SMC", SEM["stromal"]), (4.4, 7.4, "estimated balance", SEM["immune"]), (8.8, 9.8, "truth", INK)]:
    axe_top.plot([x0_ - 0.4, x1_ + 0.4], [1.08, 1.08], color=colr, lw=0.6, clip_on=False)
    axe_top.text((x0_ + x1_) / 2, 1.12, lab, ha="center", va="bottom", fontsize=5, color=shade(colr, 0.1) if colr != INK else INK, clip_on=False)
src_col = {"ascending aorta": tint(SEM["stromal"], 0.65), "AAA tissue": SEM["stromal"]}
smc_src = {"GSE155468": "ascending aorta", "GSE166676": "AAA tissue", "GSE224587": "AAA tissue", "GSE237230": "AAA tissue"}
for i, d_ in enumerate(dsets):
    axe_side.add_patch(Rectangle((0, i - 0.46), 1, 0.92, fc=src_col[smc_src[d_]], ec="none"))
    axe_side.text(-0.35, i, d_, ha="right", va="center", fontsize=5, color=INK, transform=axe_side.transData)
axe_side.set_xlim(0, 1); axe_side.set_ylim(len(dsets) - 0.5, -0.5); axe_side.axis("off")
axecb = G.ax("e", 4.0, T3 + 38.0, 17.0, 1.4); axecb.set_label("e_cbar")
axecb.imshow(np.linspace(0.4, 1, 256).reshape(1, -1), cmap=cm_e, norm=nrm, aspect="auto", extent=[0.4, 1, 0, 1])
axecb.set_yticks([]); axecb.set_xticks([0.4, 0.7, 1.0]); axecb.tick_params(labelsize=5, length=1.2, pad=0.8)
for sp in axecb.spines.values(): sp.set_linewidth(0.4)
axecb.text(0.0, 1.5, "AUC", transform=axecb.transAxes, ha="left", va="bottom", fontsize=5, color=AX)
axsk = G.ax("e", 3.0, T3 + 6.5, 19.0, 9.0); axsk.axis("off"); axsk.set_xlim(0, 19); axsk.set_ylim(0, 9); axsk.set_label("e_srckey")
axsk.text(0, 8.0, "SMC source", fontsize=5, va="center", color=AX)
for k_, (lab, cc_) in enumerate(src_col.items()):
    axsk.add_patch(Rectangle((0, 4.6 - k_ * 3.0), 1.6, 1.6, fc=cc_, ec="none")); axsk.text(2.2, 5.4 - k_ * 3.0, lab.replace("ascending","asc."), fontsize=5, va="center")

# ================= f: AAA vs AOD — same encoding as b =================
G.slot("f", 109.0, T3, 69.0, 40.0, title="Limitation: AAA vs AOD")
axf = G.ax("f", 117.0, T3 + 6.0, 35.0, 28.0); axf.set_label("f_strip")
predsF = []
for pred, meth, mk, fill, colr, lab in ROWS:
    r = cb[(cb.method == meth) & (cb.task == "GSE57691_AAA_vs_AOD") & (cb.predictor == pred)].iloc[0]
    predsF.append((r.auc, r.ci_lo, r.ci_hi, mk, fill, colr))
strip_block(axf, 0, aod.null_median.values, aod.auc.values, aod.exceed.values.astype(bool), predsF)
axf.axhline(0.5, color=SEM["q95"], lw=0.6, ls=(0, (3, 1.5)), zorder=0)
axf.set_xlim(-0.55, 5.5); axf.set_ylim(0.1, 1.0); axf.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])
axf.set_xticks(PX); axf.set_xticklabels(["null", "sig."] + [r[-1] for r in ROWS], rotation=0, fontsize=5.5); group_labels(axf, [0.0], y=-0.125)
axf.tick_params(axis="x", length=0, pad=1); axf.set_ylabel("AUC, AAA vs AOD")
axf.text(5.45, 1.0, f"{int(aods.n_exceed_q95)}/{int(aods.n)} > null q95", ha="right", va="top", fontsize=5.5, fontweight="bold", color=INK)
FF = pd.DataFrame([{"row": r[-1], "auc": p[0], "lo": p[1], "hi": p[2]} for r, p in zip(ROWS, predsF)])
write_src(FF, "fig3f_aaa_vs_aod_predictors")
# compact legend column for b/f encodings (inside f slot, right)
axl = G.ax("f", 153.5, T3 + 5.0, 25.0, 33.0); axl.axis("off"); axl.set_xlim(0, 26); axl.set_ylim(1.5, 30); axl.set_label("f_legend")
yy = 28.5
for kind, lab in [("rep", "replicating /\n> null q95"), ("non", "other\nsignatures"), ("nul", "matched null"),
                  ("bal", "balance"), ("smc", "low SMC"), ("nn", "NNLS (N)"), ("bp", "BayesPrism (BP)")]:
    if kind == "rep": axl.scatter([1.2], [yy], s=6, color=SIGC, edgecolors=INK, linewidths=0.3)
    elif kind == "non": axl.scatter([1.2], [yy], s=4, color=SEM["nonrep"], edgecolors="none")
    elif kind == "nul": axl.scatter([1.2], [yy], s=4, color=tint(SEM["null"], 0.2), edgecolors="none")
    elif kind == "bal": axl.plot(1.2, yy, "D", ms=3.2, mfc=SEM["immune"], mec=INK, mew=0.4)
    elif kind == "smc": axl.plot(1.2, yy, "o", ms=3.2, mfc=SEM["stromal"], mec=INK, mew=0.4)
    elif kind == "nn": axl.plot([0.3, 2.1], [yy, yy], color=AX, lw=0.8); axl.plot(1.2, yy, "o", ms=2.8, mfc=AX, mec=INK, mew=0.4)
    elif kind == "bp": axl.plot([0.3, 2.1], [yy, yy], color=AX, lw=0.8, ls=(0, (2, 1))); axl.plot(1.2, yy, "o", ms=2.8, mfc="white", mec=AX, mew=0.8)
    axl.text(2.9, yy, lab, fontsize=5, va="center", linespacing=1.2)
    yy -= 5.2 if "\n" in lab else 3.6

save(G, STEM)
rep = run_audits(G, STEM, rows=[["a", "b"], ["c", "d"], ["e", "f"]], cols=[["a", "c", "e"]],
                 align_axes=dax + [axc], align_ids=["d1", "d2", "d3", "d4", "c"], align_row_groups=[["d1", "d2", "d3", "d4"]],
                 exemptions=[{"panels": ["d1", "d2", "d3", "d4"], "checks": ["horizontal-gutter"],
                              "reason": "SMC pair and immune pair are separated by a wider gutter by design (two colour scales)"}])
print(json.dumps({k: (v.get("pass") if isinstance(v, dict) else v) for k, v in rep.items()}))
B = {f"{r.task}|{r.predictor}": {"nnls": None, "bayesprism": None} for r in cb.itertuples()}
for r in cb.itertuples(): B[f"{r.task}|{r.predictor}"][r.method] = r.auc
json.dump({"balance_auc": B, "median_sig_auc": {c: float(sig[sig.heldout == c].auc.median()) for c in ["GSE57691", "GSE232911"]},
           "n_sig": {c: int((sig.heldout == c).sum()) for c in ["GSE57691", "GSE232911"]},
           "group_summary": ga.to_dict("records"),
           "residual": k3[k3.metric == "auc_resid_smc"][["heldout", "method", "mean_diff", "ci_lo", "ci_hi", "n_signatures"]].to_dict("records"),
           "analysis07_min_balance_auc_by_dataset": float(ap[[c for c in ap.columns if c == "auc_lowStromal_est"]].min().iloc[0]),
           "analysis07_lowSMC_by_dataset": ap[["method", "scale", "split", "auc_lowSMC_est"]].to_dict("records"),
           "analysis07_accuracy_pooled_counts": acc[(acc.reference == "LODO") & (acc.scale == "counts") & (acc.split == "pooled") & (acc.truth == "umi")
                                            & acc.celltype.isin(["SMC", "immune"])][["method", "celltype", "pearson", "bias"]].to_dict("records"),
           "aod": {"n": int(aods.n), "median_auc": float(aods.median_auc), "q25": float(aods.auc_q25), "q75": float(aods.auc_q75),
                   "null_median": float(aods.median_null_median), "exceed": int(aods.n_exceed_q95), "expected": float(aods.expected_exceed),
                   "n_q10": int(aods["n_q_lt_0.10"]), "n_points_drawn": int(len(aod)), "n_exceed_points": int(aod.exceed.sum())},
           "heatmap_column_means": dict(zip([f"{c}|{m}|{s}" for c, m, s in cols_e], map(float, cm_mean))), "hex_max": float(HMAX), "fig3b_balance_beats": BEATS},
          open(f"{OUT}/{STEM}.numbers.json", "w"), indent=1, default=str)
