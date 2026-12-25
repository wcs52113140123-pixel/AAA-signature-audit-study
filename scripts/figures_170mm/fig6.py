"""fig6_publication_foundation.py - Fig. 6 benchmark.
a gene x metric percentile heatmap; b density volcano; c AUROC lollipop; d top-k overlap.
Data and helpers: foundation_data.py."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foundation_data import *
import matplotlib.patheffects as pe
from matplotlib.cm import ScalarMappable
STEM = "fig6_publication_foundation"; P6 = "fig6_"
H = 120; cv = Canvas(143); fig = cv.fig
HALO = [pe.withStroke(linewidth=1, foreground="white")]
GF_C, GF_L = SEM["signature"], SEM["signature_nonrep"]          # Geneformer blues
BL_C, BL_D, BL_L = IMMUNE["T"], IMMUNE["B"], IMMUNE["Plasma"]    # baseline purples
FS_COL = 5.4
OVL = fig.add_axes([0, 0, 1, 1], zorder=-1); OVL.set_xlim(0, cv.W); OVL.set_ylim(cv.H, 0); OVL.axis("off")
def hline(xa, xb, y_mm, **kw): OVL.plot([xa, xb], [y_mm + cv.oy] * 2, solid_capstyle="butt", **kw)
def marker(x_mm, y_mm, mk, fc, s=12): OVL.scatter([x_mm], [y_mm + cv.oy], s=s, marker=mk, c=fc, edgecolors="black", linewidths=0.35, clip_on=False)
cv.hline, cv.marker = hline, marker

# ===================================================================================== a: heatmap
cv.panel("a", 0, 0, 105, 136, "SMC identity genes rank top; genetic genes spread across the ranking")
CW, RH = 7.1, 4.25; X0, Y0 = 21.5, 27.0; GAP = 0.5
cols = [c for _, cs, _ in COLGRP for c in cs]
SHORTC = {"Geneformer |shift|": "|shift|", "Geneformer \u2212log10 FDR": "\u2212log10 FDR", "DE |score|": "DE |score|", "Pseudobulk |t|": "Pseudobulk |t|",
          "Detection": "Detection", "Mean expression": "Mean expr.", "AAAgen MAGMA": "AAAgen", "FinnGen MAGMA": "FinnGen"}
GRP_LBL = {"Geneformer": "Geneformer", "Expression baselines": "Baselines", "Genetics": "Genetics"}
ROWLBL = {"Top Geneformer": "Top Geneformer", "SMC identity": "SMC identity", "Inflammatory": "Inflam.", "Strict genetic": "Strict genetic"}
nrow = sum(len(g) for _, g, _ in ROWS) + 1 + len(ROWS) * GAP
ax = cv.rect(X0, Y0, CW * len(cols), RH * nrow); ax.set_xlim(0, len(cols)); ax.set_ylim(nrow, 0); ax.axis("off")
cmap_of = {c: cm for _, cs, cm in COLGRP for c in cs}
mm_x = len(cols) / (CW * len(cols)); mm_y = nrow / (RH * nrow)          # data units per mm
y = 0; ylab = []; asrc = []
def draw_row(vals, y):
    for j, c in enumerate(cols):
        v = vals[c]
        if pd.isna(v): fc = SEM["uninformative"]; gid = None
        else: fc = cmap_of[c](0.05 + 0.95 * v / 100); gid = "cmap:" + cmap_of[c].name
        rc = Rectangle((j + 0.05, y + 0.07), 0.9, 0.86, fc=fc, ec="none")
        if gid: rc.set_gid(gid)
        ax.add_patch(rc)
for gname, genes, gc in ROWS:
    y0g = y
    for g in genes:
        draw_row(PCT.loc[g], y); ylab.append((y, g, gc)); asrc.append(dict(group=gname, gene=g, **{c: PCT.loc[g, c] for c in cols}, rank_pct=T.loc[g, "pct"])); y += 1
    sx = (5.0 - X0) * mm_x
    ax.add_patch(Rectangle((sx, y0g + 0.07), 1.3 * mm_x, y - y0g - 0.14, fc=gc, ec="none", clip_on=False))
    ax.text((3.4 - X0) * mm_x, (y0g + y) / 2, ROWLBL[gname], rotation=90, ha="center", va="center", fontsize=5.4, color=gc, fontweight="bold")
    y += GAP
summ = PCT.loc[INTER_R, cols].median()
draw_row(summ, y); ylab.append((y, "Int. + strict", SEM["gen_intermediate"]))
asrc.append(dict(group="Intermediate + strict (median)", gene=f"{len(INTER_R)} genes", **summ.to_dict(), rank_pct=MEDS["Intermediate + strict"]))
for (yy, g, gc) in ylab:
    it = not g.startswith("Int.")
    ax.text(-1.2 * mm_x, yy + 0.5, g, ha="right", va="center", fontsize=5.6, style="italic" if it else "normal",
            color=SEM["ink"] if it else SEM["gen_strict"], fontweight="normal" if it else "bold")
# column headers: group header + thin rule, then vertical column labels
HDR_Y, RULE_Y = 7.6, 9.0
j0 = 0
for gl, cs, cm in COLGRP:
    xa, xb = X0 + j0 * CW + 0.6, X0 + (j0 + len(cs)) * CW - 0.6
    cv.text((xa + xb) / 2, HDR_Y, GRP_LBL[gl], fontsize=5.6, ha="center", va="center", fontweight="bold",
            color={"Geneformer": GF_C, "Expression baselines": BL_C, "Genetics": SEM["gen_strict"]}[gl])
    cv.hline(xa, xb, RULE_Y, color=SEM["axis"], lw=0.5)
    j0 += len(cs)
for j, c in enumerate(cols):
    ax.text(j + 0.5, -0.3, SHORTC[c], rotation=90, ha="center", va="bottom", fontsize=FS_COL)
# right side-bar: rank percentile, axis on top
SBX = X0 + CW * len(cols) + 3.0
axr = cv.rect(SBX, Y0, 15.0, RH * nrow); axr.set_ylim(nrow, 0); axr.set_xlim(0, 100)
for (yy, g, gc) in ylab:
    v = T.loc[g, "pct"] if not g.startswith("Int.") else MEDS["Intermediate + strict"]
    axr.barh(yy + 0.5, v, height=0.62, color=gc, edgecolor="none")
    axr.text(v + 2.5, yy + 0.5, f"{v:.0f}" if v >= 10 else ("<0.1" if v < 0.1 else f"{v:.1f}"), fontsize=5.0, va="center")
axr.set_yticks([]); axr.spines["left"].set_visible(False); axr.spines["bottom"].set_visible(False); axr.spines["top"].set_visible(True)
axr.xaxis.tick_top(); axr.set_xticks([0, 50, 100]); axr.tick_params(axis="x", labelsize=5.0, length=1.5, pad=1)
cv.text(SBX + 7.5, HDR_Y, "Percentile", fontsize=5.6, ha="center", va="center", fontweight="bold")
cv.hline(SBX - 0.4, SBX + 15.4, RULE_Y, color=SEM["axis"], lw=0.5)
cv.text(SBX + 7.5, 15.5, "0, furthest\nfrom control", fontsize=5.0, ha="center", va="center", color=SEM["axis"], linespacing=1.2)
# colour bars: one row, each under its own column group
CBY = Y0 + RH * nrow + 2.0
j0 = 0
for gl, cs, cm in COLGRP:
    cax = cv.rect(X0 + j0 * CW + 2.6, CBY, len(cs) * CW - 5.2, 1.3)
    cb = fig.colorbar(ScalarMappable(norm=Normalize(0, 100), cmap=cm), cax=cax, orientation="horizontal"); cb.outline.set_linewidth(0.3)
    cb.set_ticks([0, 50, 100] if len(cs) > 2 else [0, 100]); cb.ax.tick_params(labelsize=5.0, length=1.0, pad=0.6)
    j0 += len(cs)
cv.text(X0 - 1.2, CBY + 0.65, "Percentile", fontsize=5.4, ha="right", va="center")
src(pd.DataFrame(asrc), P6 + "a_heatmap_percentiles")
src(MET.loc[[g for _, gl, _ in ROWS for g in gl]].reset_index(), P6 + "a_heatmap_raw_values")

# ===================================================================================== b: density volcano
n_id05 = int((g3[g3.Gene_name.isin(CONTR)].Goal_end_FDR < 0.05).sum()); n_st05 = int((g3[g3.Gene_name.isin(strict)].Goal_end_FDR < 0.05).sum())
cv.panel("b", 106, 0, 74, 51, f"{n_id05}/{len(CONTR)} identity, {n_st05}/{len(STRICT_R)} strict genes at FDR < 0.05")
XL = (-1.5, 1.5); YLO, YHI = (0, 20), (20, 180)
axu = cv.rect(117.0, 14.0, 50.0, 8.0); axl = cv.rect(117.0, 23.5, 50.0, 22.0)
inr = g3.x.between(*XL); n_out = int((~inr).sum())
gst = g3[g3.Gene_name.isin(strict)]
for ax_, yl_, gy, Tf in [(axl, YLO, 24, np.sqrt), (axu, YHI, 5, lambda v: v)]:
    sel = inr & g3.y.between(*yl_)
    hb = ax_.hexbin(g3.x[sel], Tf(g3.y[sel]), gridsize=(42, gy), extent=(*XL, Tf(yl_[0]), Tf(yl_[1])), bins="log", mincnt=1, cmap=CMAP_SIG, linewidths=0, vmin=1, vmax=3000)
    sg = gst[gst.y.between(*yl_)]; ax_.scatter(sg.x, Tf(sg.y), s=13, marker="D", c=SEM["gen_strict"], edgecolors="black", linewidths=0.35, zorder=5)
    for gset, colr in [(CONTR, SEM["smc"]), (INFL, SEM["immune"])]:
        q = g3[g3.Gene_name.isin(gset) & g3.y.between(*yl_)]; ax_.scatter(q.x, Tf(q.y), s=17, c=colr, edgecolors="black", linewidths=0.4, zorder=6)
    ax_.set_xlim(*XL); ax_.set_ylim(Tf(yl_[0]), Tf(yl_[1]))
axl.axhline(np.sqrt(-np.log10(0.05)), color=SEM["null_q95"], lw=0.5, ls=(0, (3, 2)), zorder=2)
axu.spines["bottom"].set_visible(False); axu.set_xticks([]); axu.set_yticks([50, 100, 150])
axl.set_yticks(np.sqrt([0, 2, 5, 10])); axl.set_yticklabels(["0", "2", "5", "10"]); axl.set_xticks([-1.5, -1, -0.5, 0, 0.5, 1, 1.5])
axl.set_xticklabels(["\u22121.5", "\u22121", "\u22120.5", "0", "0.5", "1", "1.5"])
for ax_, yb in [(axu, 0), (axl, 1)]:
    ax_.plot([-0.012, 0.012], [yb - 0.03, yb + 0.03] if yb == 0 else [yb - 0.01, yb + 0.01], transform=ax_.transAxes, color=SEM["ink"], lw=0.6, clip_on=False)
def vlab(ax_, g, xt, yt, Tf):
    r_ = g3[g3.Gene_name == g].iloc[0]
    ax_.annotate(g, xy=(r_.x, Tf(r_.y)), xytext=(xt, yt), fontsize=5.6, style="italic", fontweight="bold", color=SEM["smc"], ha="left", va="center",
                 path_effects=HALO, zorder=8, arrowprops=dict(arrowstyle="-", lw=0.45, color=SEM["smc"], shrinkA=0.5, shrinkB=2.2))
vlab(axu, "MYH11", -0.45, 140, lambda v: v); vlab(axl, "CNN1", -1.47, np.sqrt(9.0), np.sqrt)
axl.set_xlabel("Shift toward control state (\u00d710,000)", labelpad=1); axl.set_ylabel("\u2212log10 FDR", labelpad=1); axl.yaxis.set_label_coords(-0.12, 0.62)
cax = cv.rect(169.5, 23.0, 1.4, 14.0); cb = fig.colorbar(hb, cax=cax); cb.outline.set_linewidth(0.3); cb.ax.tick_params(labelsize=5.0, length=1, pad=0.6)
cb.set_ticks([1, 10, 100, 1000]); cb.set_ticklabels(["1", "10", "100", "1,000"]); cb.ax.set_title("genes", fontsize=5.0, pad=2)
# key: one row above the plot
kx = 108.0; ky_ = 6.8
for mk, fc, lb in [("o", SEM["smc"], f"SMC identity ({len(CONTR)})"), ("o", SEM["immune"], f"Inflammatory ({len(INFL)})"), ("D", SEM["gen_strict"], f"Strict genetic ({len(STRICT_R)})")]:
    cv.marker(kx, ky_, mk, fc, s=12 if mk == "o" else 9)
    cv.text(kx + 1.8, ky_, lb, fontsize=5.4, va="center"); kx, ky_ = (138.0, 6.8) if kx < 110 and ky_ < 7 else (108.0, 10.6)
src(g3[["Gene_name", "x", "y", "Goal_end_FDR", "pct"]].assign(plotted=inr), P6 + "b_volcano")

# ===================================================================================== c: AUROC lollipop
cv.panel("c", 106, 56, 74, 45, AUC_TITLE)
ax = cv.rect(134.0, 66.0, 44.0, 29.0)
yy = np.arange(len(RL_))[::-1] + np.array([0.5 if i < 3 else 0 for i in range(len(RL_))])
ax.axhspan(yy[2] - 0.5, yy[0] + 0.5, color=GF_L, alpha=0.22, lw=0, zorder=0)
ax.axhspan(yy[-1] - 0.5, yy[3] + 0.5, color=BL_L, alpha=0.30, lw=0, zorder=0)
for (k, lab), y_ in zip(RL_, yy):
    gf = k.startswith("ISP"); cc, cd = (GF_C, GF_C) if gf else (BL_C, BL_D)
    for t, dy in [("strict", 0.17), ("intermediate_or_strict", -0.17)]:
        v = auc(t, k)
        ax.plot([0.5, v], [y_ + dy] * 2, color=cc, lw=1.0, solid_capstyle="butt", zorder=2)
        if t == "strict": ax.scatter([v], [y_ + dy], s=17, marker="D", c=cd, edgecolors="black", linewidths=0.35, zorder=3)
        else: ax.scatter([v], [y_ + dy], s=17, marker="o", c="white", edgecolors=cd, linewidths=0.9, zorder=3)
ax.axvline(0.5, color=SEM["null_q95"], lw=0.6, ls=(0, (3, 2)), zorder=1)
ax.set_yticks(yy); ax.set_yticklabels([l for _, l in RL_], fontsize=5.6); ax.tick_params(axis="y", length=0)
for t_, (k, _) in zip(ax.get_yticklabels(), RL_): t_.set_color(GF_C if k.startswith("ISP") else BL_C)
ax.set_xlim(0.3, 0.7); ax.set_xticks([0.3, 0.4, 0.5, 0.6, 0.7]); ax.set_ylim(-0.6, max(yy) + 0.6); ax.set_xlabel("AUROC for genetic genes", labelpad=1)
ax.text(0.5, max(yy) + 0.75, "chance", fontsize=5.0, color=SEM["axis"], ha="center", va="bottom")
ax.scatter([0.335], [9.5], s=12, marker="D", c=SEM["axis"], edgecolors="black", linewidths=0.35, clip_on=False); ax.text(0.35, 9.5, f"Strict ({NPOS['strict']})", fontsize=5.4, va="center")
ax.scatter([0.51], [9.5], s=12, marker="o", c="white", edgecolors=SEM["axis"], linewidths=0.9, clip_on=False); ax.text(0.525, 9.5, f"Int. + strict ({NPOS['intermediate_or_strict']})", fontsize=5.4, va="center")
src(h5, P6 + "c_auroc_benchmark")

# ===================================================================================== d: overlap
cv.panel("d", 106, 106, 74, 30, f"Harmonisation keeps {OVREF[100]*100:.0f}% of top-100 genes")
panel_overlap(cv, 118.0, 112.0, 59.0, 16.0, fs_lab=5.6)
src(pd.DataFrame({"k": KS, "fraction_shared": OV, "random_expectation": RND}), P6 + "d_topk_overlap")

num = common_numbers(); num.update(n_volcano_not_shown=n_out, n_identity_fdr05=n_id05, n_strict_fdr05_check=n_st05,
                                   n_genes_above_MYH11_y=int((g3.y > float(g3[g3.Gene_name == "MYH11"].y.iloc[0])).sum()),
                                   ADAMTS8_shift_abs_pct=float(PCT.loc["ADAMTS8", "Geneformer |shift|"]), any_tier_n=NPOS["any_tier"])
mism = check(num)
json.dump({"numbers": num, "values_checked": EXPECT, "mismatches": mism}, open(OUTD + STEM + ".numbers.json", "w"), indent=1, default=float)
legend = None
audit = finalize(cv, STEM, row_groups=[["a", "b"]], col_groups=[["b", "c", "d"]], legend_md=legend, notes=["Fig. 6"], extra={"number_mismatches": mism})
tar_sources(STEM, P6); report(audit); print("mism", mism, "id05", n_id05, "st05", n_st05, "out", n_out)
