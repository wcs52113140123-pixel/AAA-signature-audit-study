"""fig4_publication_genetics.py — Main Fig. 4 (primary panel panel d mirrored null histograms). Letters as manuscript publication.
a circos (AAAgen + FinnGen MAGMA tracks, tier highlights, atlas cell-type ring, nominal FinnGen support at centre);
b radial spoke plot of recurrent signature genes; c hypergeometric PMF ridges; d mirrored null histograms;
e gene/locus ridgelines in four single-dataset references; f half-fan polar heatmap (robustness map);
g polar lollipop of MAGMA cell-type P values.
Inputs (all read here, no typed numbers): processed/genetics/gene_genetic_support.csv, phase2/genetic_symbol_harmonisation.csv,
aaa_genetic_gene_catalogue.csv, phase2/references_by_dataset.pkl (integrated atlas pseudobulk; per-gene top cell type
reproduced with the analysis05 rule), phase2/analysis05_compartment_locus_exprmatched.csv, figure_inputs/fig4_nulls/analysis05_null_vectors.pkl,
celltype/{aaagen,finngen}_celltype.gsa.out, meta/signature_genes_long.csv, meta/signature_atlas_full.csv.
Env: python. Outputs: processed/figure_panels/fig4_publication_genetics.{pdf,svg,png,audit.json,legend.md,source_data.tar.gz}"""
import pickle, json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
from scipy.stats import hypergeom
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from panels_common import *

setup()
G = ROOT + "processed/genetics/"
STEM = "fig4_publication_genetics"; P4 = "fig4_"
# ------------------------------------------------------------------------------------------------ data
gs = pd.read_csv(G + "gene_genetic_support.csv", low_memory=False)
hm = pd.read_csv(G + "phase2/genetic_symbol_harmonisation.csv")
Gx = gs.merge(hm[["symbol", "entrez", "symbol_harmonised"]], on=["symbol", "entrez"], how="left")
Gx["sym_h"] = Gx.symbol_harmonised.fillna(Gx.symbol); Gx = Gx.drop_duplicates("sym_h")
cat = pd.read_csv(G + "aaa_genetic_gene_catalogue.csv")
n_strict, n_int = int((cat.support_tier == "strict").sum()), int((cat.support_tier == "intermediate").sum())
gl = pd.read_csv(ROOT + "meta/signature_genes_long.csv"); sa = pd.read_csv(ROOT + "meta/signature_atlas_full.csv")
gl = gl[(gl.stage == "final") & gl.hgnc_symbol.notna() & (gl.hgnc_symbol != "") & (gl.hgnc_mapping != "ambiguous_alias")
        & gl.pmid.isin(sa[sa.eligible == "yes"].pmid)]
rec = gl.drop_duplicates(["pmid", "hgnc_symbol"]).groupby("hgnc_symbol").pmid.nunique().sort_values(ascending=False)
n_sig_papers = int(gl.pmid.nunique()); n_eligible = int((sa.eligible == "yes").sum())
TIER = Gx.set_index("sym_h").support_tier
LOOSE = set(Gx[Gx.genetically_supported_loose == True].sym_h)
def tier_of(g):
    v = TIER.get(g)
    if v in ("strict", "intermediate"): return v
    return "loose" if g in LOOSE else "none"
k5 = pd.read_csv(G + "phase2/analysis05_compartment_locus_exprmatched.csv")
k5 = k5[(~k5.cpm_filter_ge1) & (k5.exclusion == "none")]
NULLS = pickle.load(open(FIG_INPUTS + "fig4_nulls/analysis05_null_vectors.pkl", "rb"))
def read_gsa(f):
    rows = [l.split() for l in open(f) if not l.startswith("#")]
    d = pd.DataFrame(rows[1:], columns=rows[0]); d = d[d.VARIABLE != "avg_expr"].copy()
    for c in ["BETA", "SE", "P"]: d[c] = d[c].astype(float)
    return d
mca = read_gsa(G + "celltype/aaagen_celltype.gsa.out"); mcf = read_gsa(G + "celltype/finngen_celltype.gsa.out")
# per-gene most specific cell type in the integrated atlas (analysis05 rule: argmax of CPM share, no CPM filter)
refs = pickle.load(open(G + "phase2/references_by_dataset.pkl", "rb"))["refs"]
ri = refs["integrated_atlas"]; ri = ri[ri.sum(1) > 0]; TOP = ri.div(ri.sum(1), axis=0).idxmax(1)
STROMAL_T = ["SMC", "Fibroblast", "Pericyte", "Endothelial"]

def pf(p):
    """P formatting used throughout Figs 4-6 publication (2 significant digits below 0.1)."""
    return f"{p:.2g}" if p < 0.1 else f"{p:.2f}"

TCOL = {"strict": SEM["gen_strict"], "intermediate": SEM["gen_intermediate"], "loose": SEM["gen_loose"], "none": SEM["null"]}
SETLAB = {"strict": "Strict", "intermediate+strict": "Intermediate + strict", "MAGMA_bonf_AAAgen": "MAGMA Bonferroni (AAAgen)",
          "FinnGen_FDR05": "FinnGen FDR < 0.05", "FinnGen_FDR05_not_AAAgen_bonf": "FinnGen-only",
          "published_signature_genes": "Published signature genes"}
REFS = ["integrated_atlas", "GSE155468", "GSE237230", "GSE166676", "GSE224587"]
REFLAB = {"integrated_atlas": "Integrated", "GSE155468": "GSE155468", "GSE237230": "GSE237230", "GSE166676": "GSE166676", "GSE224587": "GSE224587"}

bon_ = gs[gs.magma_bonf_aaagen == True]; n_bon_ = len(bon_); n_bon_nominal_ = int((bon_.magma_p_finngen < 0.05).sum())
H = 177
cv = Canvas(H); fig = cv.fig

# ================================================================================================ a: circos hero
cv.panel("a", 0, 0, 83, 79, f"{n_bon_nominal_}/{n_bon_} nominal in FinnGen")
ax = cv.rect(2, 4.5, 84, 73.5); ax.set_xlim(-49.0, 49.0); ax.set_ylim(-43.99, 43.99); ax.set_aspect("equal"); ax.axis("off")
A_AX = ax
m = Gx[Gx.magma_p_aaagen.notna() & Gx.chr.astype(str).str.isdigit()].copy(); m["chr"] = m.chr.astype(int)
m = m.sort_values(["chr", "start37"])
chrlen = m.groupby("chr").stop37.max()
GAP_TOP, GAP_CHR = 30.0, 1.1
span = 360 - GAP_TOP - 21 * GAP_CHR
cstart = {}; t = GAP_TOP / 2
for c in range(1, 23):
    cstart[c] = t; t += chrlen[c] / chrlen.sum() * span + GAP_CHR
m["theta"] = [cstart[c] + s / chrlen.sum() * span for c, s in zip(m.chr, m.start37)]
m["la"] = -np.log10(m.magma_p_aaagen); m["lf"] = -np.log10(m.magma_p_finngen)
R_LAB, R_CHR, R_ID0, R_ID1 = 37.4, 34.15, 33.0, 35.3
TA = (20.4, 31.9, 0, 23.0)       # AAAgen track radii and value range
TF = (11.6, 17.6, 0, 10.0)       # FinnGen track
RC0, RC1 = 9.0, 10.5             # cell-type ring for tiered genes
def rmap(v, T): return T[0] + (np.clip(v, T[2], T[3]) - T[2]) / (T[3] - T[2]) * (T[1] - T[0])
# ideogram
for c in range(1, 23):
    t0 = cstart[c]; t1 = t0 + chrlen[c] / chrlen.sum() * span
    annulus(ax, t0, t1, R_ID0, R_ID1, fc=SEM["null_q95"] if c % 2 else "#6E6E6E", ec="none")
    x_, y_ = xy((t0 + t1) / 2, R_CHR); ax.text(x_, y_, (str(c) if c < 17 or c % 2 == 0 else ""), ha="center", va="center", fontsize=5.2, rotation=tan_rot((t0 + t1) / 2),
                                               color="white", fontweight="bold")
# track grids, references
for T, ticks in [(TA, [0, 10, 20]), (TF, [0, 5, 10])]:
    for v in ticks: arc_line(ax, GAP_TOP / 2, 360 - GAP_TOP / 2, rmap(v, T), color=SEM["null_band"], lw=0.3, zorder=0)
n_test = int(gs.magma_p_aaagen.notna().sum()); bonf = 0.05 / n_test
arc_line(ax, GAP_TOP / 2, 360 - GAP_TOP / 2, rmap(-np.log10(bonf), TA), color=SEM["null_q95"], lw=0.5, ls=(0, (3, 2)), zorder=3)
arc_line(ax, GAP_TOP / 2, 360 - GAP_TOP / 2, rmap(-np.log10(0.05), TF), color=SEM["null_q95"], lw=0.5, ls=(0, (1, 1.2)), zorder=3)
# points
for T, col in [(TA, "la"), (TF, "lf")]:
    q = m[~m.support_tier.isin(["strict", "intermediate"]) & m[col].notna()]
    for par, cc in [(1, SEM["null"]), (0, SEM["null_q95"])]:
        qq = q[q.chr % 2 == par]; x_, y_ = xy(qq.theta, rmap(qq[col], T))
        ax.scatter(x_, y_, s=0.35, c=cc, edgecolors="none", rasterized=True, zorder=1)
    for tier, s_, ec, z in [("intermediate", 3.2, "none", 4), ("strict", 8, "black", 5)]:
        qq = m[(m.support_tier == tier) & m[col].notna()]; x_, y_ = xy(qq.theta, rmap(qq[col], T))
        ax.scatter(x_, y_, s=s_, c=TCOL[tier], edgecolors=ec, linewidths=0.4 if ec == "black" else 0, zorder=z)
# radial axes in the top gap
for T, ticks, lab in [(TA, [0, 10, 20], "AAAgen"), (TF, [0, 10], "FinnGen")]:
    ax.plot([0, 0], [T[0], T[1]], color=SEM["ink"], lw=0.5)
    for v in ticks:
        ax.plot([-0.6, 0], [rmap(v, T)] * 2, color=SEM["ink"], lw=0.5)
        ax.text(-0.9, rmap(v, T), str(v), ha="right", va="center", fontsize=5.2)
    ax.text(0.8, (T[0] + T[1]) / 2 + (1.6 if lab == "AAAgen" else 0), lab, rotation=90, ha="left", va="center", fontsize=5.5, fontweight="bold", color=SEM["ink"])
ax.text(0, R_ID1 + 0.6, "\u2212log10 P", ha="center", va="bottom", fontsize=5.2)
# cell-type ring for tiered genes (atlas top cell type, analysis05 rule)
tiered = m[m.support_tier.isin(["strict", "intermediate"])].copy()
tiered["top"] = [TOP.get(s, "absent") for s in tiered.sym_h]
for r_ in tiered.itertuples():
    cc = SEM["stromal"] if r_.top in STROMAL_T else (SEM["immune"] if r_.top != "absent" else SEM["null_band"])
    x0_, y0_ = xy(r_.theta, RC0); x1_, y1_ = xy(r_.theta, RC1)
    ax.plot([x0_, x1_], [y0_, y1_], color=cc, lw=0.7, solid_capstyle="butt", zorder=3)
# centre donuts: nominal FinnGen support (parts of a whole)
both = m[m.magma_p_finngen.notna()]
bon = gs[gs.magma_bonf_aaagen == True]; n_bon = len(bon); n_bon_nominal = int((bon.magma_p_finngen < 0.05).sum())
lo = gs[(gs.magma_p_aaagen > 0.5) & gs.magma_p_finngen.notna()]; n_lo = len(lo); n_lo_nominal = int((lo.magma_p_finngen < 0.05).sum())
for (r0_, r1_), (k_, n_), cc in [((5.6, 8.3), (n_bon_nominal, n_bon), SEM["gen_intermediate"]), ((2.4, 5.1), (n_lo_nominal, n_lo), SEM["null_q95"])]:
    f_ = k_ / n_
    annulus(ax, 0, 360 * f_, r0_, r1_, fc=cc, ec="none")
    annulus(ax, 360 * f_ + 1.5, 358.5, r0_, r1_, fc=SEM["null_band"], ec="none")
    tm_ = 180.0
    xt_, yt_ = xy(tm_, (r0_ + r1_) / 2)
    ax.text(xt_, yt_, f"{f_*100:.1f}%", fontsize=5.2, ha="center", va="center", rotation=tan_rot(tm_), fontweight="bold",
            color="white" if f_ > 0.3 else SEM["ink"], zorder=6)
# strict gene labels: horizontal, repelled vertically within each side of the circle
st = m[m.support_tier == "strict"].sort_values("theta").copy()
RL = R_ID1 + 2.6
st["x0"], st["y0"] = xy(st.theta, RL)
st["side"] = np.where(st.theta > 180, -1, 1)
st["ylab"] = st.y0
for sd in (-1, 1):
    ix = st.index[st.side == sd]; ys = st.loc[ix, "y0"].sort_values()
    yv = ys.values.copy()
    for _ in range(2000):
        moved = False
        for k_ in range(1, len(yv)):
            if yv[k_] - yv[k_ - 1] < 3.3:
                d_ = (3.3 - (yv[k_] - yv[k_ - 1])) / 2; yv[k_ - 1] -= d_; yv[k_] += d_; moved = True
        if not moved: break
    st.loc[ys.index, "ylab"] = yv
for r_ in st.itertuples():
    yl = r_.ylab; xl = r_.side * np.sqrt(max(RL ** 2 - yl ** 2, 0)) if abs(yl) < RL else r_.x0
    xl = xl + r_.side * 0.8
    xa_, ya_ = xy(r_.theta, R_ID1 + 1.0); xb_, yb_ = xy(r_.theta, R_ID1 + 1.8)
    ax.plot([xa_, xb_, xl], [ya_, yb_, yl], color=SEM["gen_strict"], lw=0.5, zorder=2, solid_capstyle="butt")
    ax.text(xl + r_.side * 0.5, yl, r_.sym_h, fontsize=5.5, style="italic", color=SEM["gen_strict"], ha="left" if r_.side > 0 else "right", va="center")
# compact corner keys
def key_dot(x, y, s_, c_, ec_, lab):
    ax.scatter([x], [y], s=s_, c=c_, edgecolors=ec_, linewidths=0.4 if ec_ == "black" else 0); ax.text(x + 1.6, y, lab, fontsize=5.5, va="center")
key_dot(-47.5, 41.0, 8, SEM["gen_strict"], "black", "Strict"); key_dot(-47.5, 37.3, 3.2, SEM["gen_intermediate"], "none", "Intermediate")
for i_, (cc_, lab_) in enumerate([(SEM["stromal"], "Stromal"), (SEM["immune"], "Immune"), (SEM["null_band"], "Not in atlas")]):
    ax.plot([32.0, 33.6], [-35.6 - i_ * 3.5] * 2, color=cc_, lw=2.2, solid_capstyle="butt"); ax.text(34.4, -35.6 - i_ * 3.5, lab_, fontsize=5.5, va="center")
ax.plot([32.0, 34.4], [41.0, 41.0], color=SEM["null_q95"], lw=0.5, ls=(0, (3, 2))); ax.text(35.0, 41.0, "Bonferroni", fontsize=5.5, va="center")
ax.plot([32.0, 34.4], [37.3, 37.3], color=SEM["null_q95"], lw=0.5, ls=(0, (1, 1.2))); ax.text(35.0, 37.3, "P = 0.05", fontsize=5.5, va="center")
src(pd.concat([cat[["symbol", "support_tier", "magma_p_aaagen", "magma_p_finngen", "coloc_aorta_PP.H4", "coloc_tibial_PP.H4",
                    "coloc_pqtl_PP.H4", "n_methods_supported", "n_published_signatures"]]]), P4 + "a_catalogue_tiered_genes")
src(m[["sym_h", "chr", "start37", "magma_p_aaagen", "magma_p_finngen", "support_tier", "theta"]].rename(columns={"sym_h": "symbol"}), P4 + "a_circos_gene_tracks")
src(tiered[["sym_h", "support_tier", "top"]].rename(columns={"sym_h": "symbol", "top": "atlas_top_celltype_analysis05_rule"}), P4 + "a_celltype_ring")
src(pd.DataFrame([dict(set="AAAgen Bonferroni", n=n_bon, n_nominal_finngen_p05=n_bon_nominal, fraction=n_bon_nominal / n_bon),
                  dict(set="AAAgen P > 0.5 (FinnGen tested)", n=n_lo, n_nominal_finngen_p05=n_lo_nominal, fraction=n_lo_nominal / n_lo)]), P4 + "a_replication_donut")

# ================================================================================================ b: ranked lollipop
top = rec[rec >= 3].rename("n_signatures").to_frame(); top["tier"] = [tier_of(x) for x in top.index]
top = top.reset_index().sort_values(["n_signatures", "hgnc_symbol"], ascending=[False, True]).reset_index(drop=True)
n_gen_top = int((top.tier != "none").sum())
cv.panel("b", 88, 0, 92, 38, f"{n_gen_top} of {len(top)} recurrent genes tiered")
ax = cv.rect(98.0, 5.0, 81.5, 20.0)
xb_ = np.arange(len(top))
for x_, r_ in zip(xb_, top.itertuples()):
    cc = TCOL[r_.tier]; tiered_ = r_.tier != "none"
    ax.plot([x_, x_], [0, r_.n_signatures], color=cc if tiered_ else SEM["null_band"], lw=1.1 if tiered_ else 0.9, solid_capstyle="butt", zorder=1)
    ax.scatter([x_], [r_.n_signatures], s=15 if tiered_ else 10, c=cc if tiered_ else SEM["axis"], edgecolors="none", zorder=3)
ax.set_xticks(xb_); ax.set_xticklabels(top.hgnc_symbol, rotation=90, fontsize=5.3); italic_ticks(ax, "x")
for t_, r_ in zip(ax.get_xticklabels(), top.itertuples()):
    if r_.tier != "none": t_.set_color(SEM["gen_strict"]); t_.set_fontweight("bold")
ax.tick_params(axis="x", length=0, pad=1.2)
ax.set_ylim(0, top.n_signatures.max() + 0.8); ax.set_xlim(-0.6, len(top) - 0.4); ax.set_yticks([0, 3, 6, 9, 12])
ax.axhline(3, color=SEM["null_q95"], lw=0.5, ls=(0, (2, 1.5)), zorder=0)
ax.set_ylabel(f"Signatures (of {n_sig_papers})", fontsize=6)
ax.scatter([13.2], [11.8], s=15, c=SEM["gen_intermediate"], edgecolors="none"); ax.text(13.65, 11.8, "Intermediate tier", fontsize=5.5, va="center")
ax.scatter([13.2], [9.8], s=10, c=SEM["axis"], edgecolors="none"); ax.text(13.65, 9.8, "Not tiered", fontsize=5.5, va="center")
src(top.rename(columns={"hgnc_symbol": "gene"}).assign(n_signature_papers=n_sig_papers), P4 + "b_recurrent_signature_genes")

# ================================================================================================ c: waffle of signature genes by tier
cv.panel("c", 88, 42, 92, 37, "No significant overlap enrichment")
ax = cv.rect(109.0, 47.0, 70.0, 23.5)
U = set(Gx.sym_h); sigU = set(rec.index) & U
sets = {"Strict": set(Gx[Gx.support_tier == "strict"].sym_h),
        "Intermediate\n+ strict": set(Gx[Gx.support_tier.isin(["strict", "intermediate"])].sym_h),
        "Any tier\n(incl. loose)": set(Gx[Gx.support_tier.isin(["strict", "intermediate"])].sym_h) | LOOSE}
rows = []; kk = np.arange(0, 26); RH = 0.85
for i, (nm, S) in enumerate(sets.items()):
    hg = hypergeom(len(U), len(S), len(sigU)); k = len(S & sigU); y0 = len(sets) - 1 - i
    pm = hg.pmf(kk); lo_, hi_ = hg.ppf(0.025), hg.ppf(0.975)
    inr = (kk >= lo_) & (kk <= hi_)
    ax.bar(kk[inr], pm[inr] / pm.max() * RH, bottom=y0, width=0.8, color=SEM["null"], lw=0)
    ax.bar(kk[~inr], pm[~inr] / pm.max() * RH, bottom=y0, width=0.8, color=SEM["null_band"], lw=0)
    ax.plot([hg.mean()] * 2, [y0 - 0.08, y0 + RH + 0.05], color=SEM["null_q95"], lw=0.6, ls=(0, (2, 1.2)))
    colc = [SEM["gen_strict"], SEM["gen_intermediate"], SEM["gen_loose"]][i]
    ax.scatter([k], [y0 + 0.02], s=20, c=colc, edgecolors="black", linewidths=0.5, zorder=4, marker="D")
    ax.axhline(y0, color=SEM["ink"], lw=0.4, xmin=0, xmax=1)
    ax.text(25.8, y0 + 0.42, f"{k} vs {hg.mean():.1f}\nP = {pf(hg.sf(k - 1))}", fontsize=5.5, va="center", ha="right", linespacing=1.15)
    rows.append(dict(set=nm.replace("\n", " "), n_set=len(S), n_signature_genes_in_universe=len(sigU), universe=len(U),
                     observed_overlap=k, expected=hg.mean(), q025=lo_, q975=hi_, p_enrichment=hg.sf(k - 1)))
ov = pd.DataFrame(rows)
ax.set_yticks([len(sets) - 1 - i + 0.35 for i in range(len(sets))]); ax.set_yticklabels(list(sets.keys()), linespacing=1.15, fontsize=5.5)
ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
ax.set_xlim(-0.8, 26); ax.set_ylim(-0.12, len(sets) - 0.05)
ax.set_xlabel(f"Signature genes in tier (of {len(sigU)})")
src(ov, P4 + "c_overlap_hypergeometric")

# ================================================================================================ d: mirrored null histograms
key = ("integrated_atlas", False, "intermediate+strict", "none")
NV = NULLS[key]; row = k5[(k5.reference == "integrated_atlas") & (k5.gene_set == "intermediate+strict")].iloc[0]
assert abs(NV["gene_obs"] - row.frac_stromal) < 1e-12 and abs(NV["locus_obs"] - row.locus_frac_stromal) < 1e-12
cv.panel("d", 0, 80, 114, 51, f"{row.frac_stromal*100:.1f}% and {row.locus_frac_stromal*100:.1f}% stromal vs {NV['gene_null'].mean()*100:.1f}% and {NV['locus_null'].mean()*100:.1f}% null")
ax = cv.rect(11.0, 85.5, 101.0, 36.0)
bins = np.linspace(0.30, 0.74, 45); dsrc = []
for sgn, lvl, obs, nul, p, nn in [(1, "Gene level", row.frac_stromal, NV["gene_null"], row.exprmatched_p_stromal, f"{int(row.n_genes)} genes; expression-decile-matched null"),
                                  (-1, "Locus level", row.locus_frac_stromal, NV["locus_null"], row.locusperm_p_stromal, f"{int(row.n_loci_1Mb)} 1-Mb loci; whole-locus permutation null")]:
    hc, _ = np.histogram(nul, bins=bins); hp = hc / len(nul) * 100
    xs_ = np.repeat(bins, 2)[1:-1]; ys_ = np.repeat(hp, 2) * sgn
    ax.fill_between(xs_, 0, ys_, color=SEM["null"], lw=0, alpha=0.85 if sgn > 0 else 0.6)
    ax.plot(xs_, ys_, color=SEM["null_q95"], lw=0.4)
    q95 = np.quantile(nul, 0.95)
    ax.plot([q95, q95], [0, sgn * 12.5], color=SEM["null_q95"], lw=0.6, ls=(0, (3, 2)))
    ax.plot([obs, obs], [0, sgn * 15], color=SEM["gen_strict"], lw=2.0, solid_capstyle="butt")
    ax.scatter([obs], [sgn * 15], s=34, marker="D", c=SEM["gen_strict"], edgecolors="black", linewidths=0.4, zorder=4)
    ax.text(obs + 0.006, sgn * 15.0, f"{obs*100:.1f}%", color=SEM["gen_strict"], fontsize=8, ha="left", va="center", fontweight="bold")
    ax.text(obs + 0.006, sgn * 11.6, f"P = {pf(p)}", color=SEM["ink"], fontsize=6.5, ha="left", va="center")
    ax.text(np.mean(nul), sgn * 15.3, f"null {np.mean(nul)*100:.1f}%", fontsize=6.2, ha="center", va="center", color=SEM["axis"])
    ax.text(0.302, sgn * 15.0, lvl.split()[0] + (f" (n = {int(row.n_genes)} genes)" if sgn > 0 else f" (n = {int(row.n_loci_1Mb)} loci)"), fontsize=6.5, ha="left", va="center", color=SEM["ink"])
    dsrc.append(pd.DataFrame({"level": lvl, "null_draw_stromal_fraction": nul, "observed": obs, "p_stromal": p}))
ax.axhline(0, color=SEM["ink"], lw=0.6)
ax.set_xlim(0.30, 0.74); ax.set_ylim(-18.5, 18.5)
ax.set_yticks([-15, -10, -5, 0, 5, 10, 15]); ax.set_yticklabels(["15", "10", "5", "0", "5", "10", "15"])
ax.set_ylabel("Null draws (%)", fontsize=7)
ax.tick_params(labelsize=6.2)
ax.set_xlabel("Stromal-specific (%)", fontsize=7); ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v*100:.0f}"))
src(pd.concat(dsrc), P4 + "d_null_distributions_integrated_intermediate_strict")

# ================================================================================================ e: null-draw strips, 4 references x 2 levels
n_locus_sig_ = int(sum((k5[(k5.reference == r_) & (k5.gene_set == "intermediate+strict")].locusperm_p_stromal.iloc[0] < 0.05) for r_ in REFS[1:]))
cv.panel("e", 117, 80, 63, 51, f"Locus skew in {n_locus_sig_}/4 references")
grid = np.linspace(0.22, 0.82, 300); esrc = []; e_axes = []
for j, lvl in enumerate(["gene", "locus"]):
    ax = cv.rect(136.5 + j * 22.0, 88.5, 20.5, 33.0); e_axes.append(ax)
    for i, ref in enumerate(REFS[1:]):
        y0 = 3 - i
        rr = k5[(k5.reference == ref) & (k5.gene_set == "intermediate+strict")].iloc[0]
        NVr = NULLS[(ref, False, "intermediate+strict", "none")]
        nul = NVr[lvl + "_null"]; obs = rr.frac_stromal if lvl == "gene" else rr.locus_frac_stromal
        p = rr.exprmatched_p_stromal if lvl == "gene" else rr.locusperm_p_stromal
        dens = kde(nul, grid); dens = dens / dens.max() * 1.1
        ax.fill_between(grid, y0, y0 + dens, color=SEM["null"], lw=0, alpha=0.75, zorder=2 + i)
        ax.plot(grid, y0 + dens, color="white", lw=0.5, zorder=2 + i)
        q95 = np.quantile(nul, 0.95)
        ax.plot([q95, q95], [y0, y0 + 0.75], color=SEM["null_q95"], lw=0.6, ls=(0, (2, 1.2)), zorder=6)
        sig = p < 0.05
        ax.scatter([obs], [y0 + 0.12], s=16, marker="D", c=SEM["gen_strict"] if sig else "white", edgecolors=SEM["gen_strict"] if not sig else "black",
                   linewidths=0.4 if sig else 0.8, zorder=8)
        ax.text(0.81, y0 + 0.62, pf(p), fontsize=5.3, ha="right", va="center", fontweight="bold" if sig else "normal",
                color=SEM["ink"] if sig else SEM["axis"], zorder=9)
        ax.axhline(y0, color=SEM["ink"], lw=0.3, zorder=1)
        esrc.append(dict(reference=ref, level=lvl, observed=obs, null_mean=np.mean(nul), null_q025=np.quantile(nul, .025),
                         null_q975=np.quantile(nul, .975), null_q95=q95, p_stromal=p, n_genes=rr.n_genes, n_loci=rr.n_loci_1Mb))
    ax.set_xlim(0.25, 0.82); ax.set_ylim(-0.1, 4.25); ax.set_xticks([0.3, 0.5, 0.7])
    ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v*100:.0f}"))
    ax.set_yticks([3 - i + 0.3 for i in range(4)]); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
    if j == 0: ax.set_yticklabels(REFS[1:], fontsize=5.5)
    else: ax.set_yticklabels([])
    ax.set_title("Gene" if lvl == "gene" else "Locus", fontsize=6, loc="center", pad=1.5)
    ax.set_xlabel("Stromal (%)")
e_df = pd.DataFrame(esrc); src(e_df, P4 + "e_single_reference_consistency")

# ================================================================================================ f: rectangular bubble heatmap
cv.panel("f", 0, 132, 114, 43, "Not robust for strict or FinnGen-only sets")
ax = cv.rect(39.0, 143.5, 57.0, 27.0)
SETS = ["intermediate+strict", "MAGMA_bonf_AAAgen", "strict", "FinnGen_FDR05", "FinnGen_FDR05_not_AAAgen_bonf", "published_signature_genes"]
cols = [(r, lv) for r in REFS for lv in ("gene", "locus")]
fsrc = []
for s_ in SETS:
    for (r, lv) in cols:
        q = k5[(k5.reference == r) & (k5.gene_set == s_)].iloc[0]
        if lv == "gene": obs, nm, p = q.frac_stromal, q.exprmatched_null_frac, q.exprmatched_p_stromal
        else: obs, nm, p = q.locus_frac_stromal, q.locusperm_null_frac, q.locusperm_p_stromal
        fsrc.append(dict(gene_set=s_, reference=r, level=lv, n_genes=q.n_genes, n_loci=q.n_loci_1Mb, observed=obs, null_mean=nm, excess=obs - nm, p_stromal=p))
F = pd.DataFrame(fsrc)
VM = 0.25
yi = {s_: len(SETS) - 1 - i for i, s_ in enumerate(SETS)}; xj = {c: j + (j // 2) * 0.45 for j, c in enumerate(cols)}
def bsize(p): return 4 + np.clip(-np.log10(p), 0, 4) * 15
sc = ax.scatter(F.apply(lambda r: xj[(r.reference, r.level)], axis=1), F.gene_set.map(yi), s=bsize(F.p_stromal), c=F.excess, cmap=DIV_SI,
                vmin=-VM, vmax=VM, edgecolors=np.where(F.p_stromal < 0.05, SEM["ink"], "none"), linewidths=0.5, zorder=3)
ax.set_yticks([yi[s_] for s_ in SETS]); ax.set_yticklabels([SETLAB[s_] for s_ in SETS])
ax.get_yticklabels()[-1].set_color(SEM["signature"])
ax.set_xticks([xj[c] for c in cols]); ax.set_xticklabels(["G", "L"] * len(REFS), fontsize=5.2)
for r in REFS:
    ax.text((xj[(r, "gene")] + xj[(r, "locus")]) / 2, len(SETS) - 0.35, REFLAB[r].replace("GSE","GSE\n"), linespacing=1.05, ha="center", va="bottom", fontsize=5.5,
            fontweight="bold" if r == "integrated_atlas" else "normal")
ax.set_xlim(-0.6, max(xj.values()) + 0.6); ax.set_ylim(-0.6, len(SETS) - 0.4)
for sp in ["left", "bottom"]: ax.spines[sp].set_visible(False)
ax.tick_params(length=0)
for y_ in range(len(SETS)): ax.axhline(y_, color=SEM["uninformative"], lw=0.4, zorder=0)
cax = cv.rect(101.0, 143.5, 1.4, 11.5)
cb = fig.colorbar(sc, cax=cax); cb.outline.set_linewidth(0.3); cb.set_ticks([-0.2, 0, 0.2]); cb.ax.tick_params(labelsize=5.2, length=1.2, pad=0.8)
cb.ax.set_title("excess", fontsize=5.2, pad=1.5, loc="left")
kax = cv.rect(100.0, 158.0, 12.0, 12.5); kax.axis("off"); kax.set_xlim(0, 12); kax.set_ylim(0, 12)
for k_, pv in enumerate([0.05, 0.01, 0.001]):
    kax.scatter([2.6], [10.0 - k_ * 3.8], s=bsize(pv * 0.999), facecolors="white", edgecolors=SEM["ink"], linewidths=0.5)
    kax.text(5.2, 10.0 - k_ * 3.8, f"{pv:g}", fontsize=5.2, va="center")
src(F, P4 + "f_robustness_map")

# ================================================================================================ g: MAGMA cell-type bars
cv.panel("g", 117, 132, 63, 43, "Cell-type MAGMA: nominal only")
ax = cv.rect(140.0, 137.0, 39.0, 31.0)
order = ["SMC", "Fibroblast", "Pericyte", "Endothelial", "Macrophage_Mono", "DC", "Neutrophil", "Mast", "T", "NK", "B", "Plasma"]
ma = mca.set_index("VARIABLE").loc[order]; mf = mcf.set_index("VARIABLE").loc[order]
bonf_ct = 0.05 / len(order)
yy = np.arange(len(order))[::-1]
ax.barh(yy + 0.19, -np.log10(ma.P), height=0.36, color=[CELL[c] for c in order], edgecolor="none", zorder=2)
ax.barh(yy - 0.19, -np.log10(mf.P), height=0.36, color="white", edgecolor=[CELL[c] for c in order], linewidth=0.7, zorder=2)
ax.axvline(-np.log10(0.05), color=SEM["null_q95"], lw=0.6, ls=(0, (1, 1.2)), zorder=3)
ax.axvline(-np.log10(bonf_ct), color=SEM["null_q95"], lw=0.6, ls=(0, (3, 2)), zorder=3)
ax.set_yticks(yy); ax.set_yticklabels([c.replace("_", "/") for c in order]); ax.tick_params(axis="y", length=0)
ax.set_xlim(0, 2.6); ax.set_ylim(-0.6, len(order) - 0.4); ax.set_xlabel("\u2212log10 P")
ax.text(-np.log10(0.05) + 0.04, len(order) - 0.55, "0.05", fontsize=5.2, va="bottom", color=SEM["null_q95"])
ax.text(-np.log10(bonf_ct) - 0.04, len(order) - 0.55, "Bonf.", fontsize=5.2, va="bottom", ha="right", color=SEM["null_q95"])
ax.add_patch(Rectangle((1.36, 1.55), 0.16, 0.5, fc=SEM["axis"], ec="none")); ax.text(1.57, 1.8, "AAAgen", fontsize=5.5, va="center")
ax.add_patch(Rectangle((1.36, 0.25), 0.16, 0.5, fc="white", ec=SEM["axis"], lw=0.7)); ax.text(1.57, 0.5, "FinnGen", fontsize=5.5, va="center")
n_nom_a = int((ma.P < 0.05).sum()); n_bonf = int((ma.P < bonf_ct).sum() + (mf.P < bonf_ct).sum())
src(pd.concat([ma.reset_index().assign(gwas="AAAgen"), mf.reset_index().assign(gwas="FinnGen")])[["gwas", "VARIABLE", "NGENES", "BETA", "SE", "P"]]
    .rename(columns={"VARIABLE": "cell_type"}).assign(bonferroni_threshold=bonf_ct), P4 + "g_magma_celltype")

# ================================================================================================ numbers, legend, audit
it = k5[(k5.reference == "integrated_atlas")].set_index("gene_set")
e_df = pd.DataFrame(esrc)
num = dict(gene_obs=it.loc["intermediate+strict", "frac_stromal"], gene_null=it.loc["intermediate+strict", "exprmatched_null_frac"],
           gene_p=it.loc["intermediate+strict", "exprmatched_p_stromal"], locus_obs=it.loc["intermediate+strict", "locus_frac_stromal"],
           locus_null=it.loc["intermediate+strict", "locusperm_null_frac"], locus_p=it.loc["intermediate+strict", "locusperm_p_stromal"],
           n_genes=int(it.loc["intermediate+strict", "n_genes"]), n_loci=int(it.loc["intermediate+strict", "n_loci_1Mb"]),
           strict_gene_p=it.loc["strict", "exprmatched_p_stromal"], strict_locus_p=it.loc["strict", "locusperm_p_stromal"],
           finn_locus_p=it.loc["FinnGen_FDR05", "locusperm_p_stromal"], sig_gene_obs=it.loc["published_signature_genes", "frac_stromal"],
           sig_gene_null=it.loc["published_signature_genes", "exprmatched_null_frac"], n_strict=n_strict, n_int=n_int,
           n_recurrent=len(top), n_recurrent_tiered=n_gen_top, n_sig_genes=len(rec), n_sig_genes_universe=len(sigU), universe=len(U),
           overlap_int_strict=int(ov.observed_overlap[1]), overlap_int_strict_exp=float(ov.expected[1]), overlap_p=float(ov.p_enrichment[1]),
           magma_ct_nominal_aaagen=n_nom_a, magma_ct_bonf=n_bonf, n_papers=n_sig_papers, n_bon=n_bon, n_bon_nominal=n_bon_nominal,
           frac_bon_nominal=n_bon_nominal / n_bon, n_lo=n_lo, frac_lo_nominal=n_lo_nominal / n_lo, n_genes_scatter=len(both), n_test=n_test,
           ring_stromal_frac=float(tiered[tiered.top != "absent"].top.isin(STROMAL_T).mean()), ring_n_in_atlas=int((tiered.top != "absent").sum()),
           e_locus_p_min=e_df[e_df.level == "locus"].p_stromal.min(), e_locus_p_max=e_df[e_df.level == "locus"].p_stromal.max(),
           e_gene_p_155468=float(e_df[(e_df.level == "gene") & (e_df.reference == "GSE155468")].p_stromal.iloc[0]),
           e_gene_p_others_min=e_df[(e_df.level == "gene") & (e_df.reference != "GSE155468")].p_stromal.min(),
           e_gene_p_others_max=e_df[(e_df.level == "gene") & (e_df.reference != "GSE155468")].p_stromal.max())
summary_expect = dict(gene_obs=0.594, gene_null=0.457, gene_p=0.001, locus_obs=0.684, locus_null=0.451, locus_p=0.0002,
                      strict_gene_p=0.25, strict_locus_p=0.19, finn_locus_p=0.053, sig_gene_obs=0.396, sig_gene_null=0.413,
                      n_bon=261, n_bon_nominal=174, frac_bon_nominal=0.667, frac_lo_nominal=0.081, n_strict=11, n_int=161, n_genes=165, n_loci=67,
                      n_recurrent=20, n_recurrent_tiered=1, n_sig_genes_universe=320, e_gene_p_155468=0.16)
mism = []
for k, v in summary_expect.items():
    dec = len(repr(v).split(".")[1]) if "." in repr(v) else 0
    if round(num[k], dec) != round(v, dec): mism.append(f"Fig4 {k}: data {num[k]:.5f} vs manuscript/summary {v}")
if abs(num["ring_stromal_frac"] - num["gene_obs"]) > 1e-9: mism.append(f"Fig4 ring stromal fraction {num['ring_stromal_frac']:.4f} != gene_obs")
json.dump({"numbers": num, "values_checked": summary_expect, "mismatches": mism}, open(OUTD + STEM + ".numbers.json", "w"), indent=1, default=float)

ovs = "; ".join(f"{r.set.replace('(incl. loose)', 'including loose')} {int(r.observed_overlap)} vs {r.expected:.1f} expected, P = {pf(r.p_enrichment)}" for r in ov.itertuples())
eP = {(r.reference, r.level): r.p_stromal for r in e_df.itertuples()}
eps = "; ".join(f"{ref} {pf(eP[(ref, 'gene')])} / {pf(eP[(ref, 'locus')])}" for ref in REFS[1:])
fn = "; ".join(f"{SETLAB[s_]} {int(F[(F.gene_set == s_) & (F.reference == 'integrated_atlas')].n_genes.iloc[0])} / {int(F[(F.gene_set == s_) & (F.reference == 'integrated_atlas')].n_loci.iloc[0])}" for s_ in SETS)
legend = f"""# Figure 4. Genetically supported genes favour stromal cells and rarely overlap published signatures.

Panels d–g are exploratory analyses added after the primary results (Supplementary Note 2).
**(a)** Circular genome view of gene-level MAGMA evidence for {len(m):,} autosomal genes (unique HGNC-harmonised symbols; MAGMA tested {n_test:,} genes, {n_test - len(m)} of which share a harmonised symbol with another, and the Bonferroni denominator uses all {n_test:,} tests; GRCh37; chromosomes clockwise from the top; radial axes in the top gap). Outer track, AAAgen discovery meta-analysis (−log10 P, 0–23; dashed ring, Bonferroni 0.05/{n_test:,}); middle track, independent FinnGen R13 replication (−log10 P, 0–10; dotted ring, P = 0.05). Grey points, untiered genes; light green, intermediate tier ({n_int} genes; MAGMA Bonferroni plus FinnGen replication and one method); dark green with black edge and labelled, strict tier ({n_strict} genes; ≥ 2 of MAGMA Bonferroni, aorta/tibial-artery eQTL colocalisation PP.H4 > 0.8, pQTL colocalisation PP.H4 > 0.8, plus FinnGen replication = MAGMA P < 0.05 with concordant lead-SNP direction). Inner ring, compartment of the most specific atlas cell type of each tiered gene (orange, stromal: SMC, fibroblast, pericyte, endothelial; berry, immune; grey, not in the atlas; {num['ring_n_in_atlas']} of {len(tiered)} genes in the atlas). Centre donuts (parts of a whole), fraction with nominal support in FinnGen at P < 0.05: outer, {n_bon_nominal} of {n_bon} AAAgen Bonferroni genes ({n_bon_nominal/n_bon*100:.1f}%); inner, {n_lo_nominal:,} of {n_lo:,} genes with AAAgen P > 0.5 ({n_lo_nominal/n_lo*100:.1f}%). APOB and VEGFA had discordant lead-variant directions, leaving 172 of the 174 nominally supported genes in the strict and intermediate tiers (Table S8_FinnGen). The gene-level AAAgen-versus-FinnGen scatter is in Supplementary Fig. S4d.
**(b)** The {len(top)} genes found in ≥ 3 of {n_sig_papers} published AAA signatures, ranked by the number of signatures containing them (dashed line, the ≥ 3 inclusion threshold). {n_gen_top} gene ({', '.join(top[top.tier != 'none'].hgnc_symbol)}, intermediate tier; green) is tiered; the others (grey) have no genetic support at any tier.
**(c)** Overlap of the {len(sigU)} signature genes in the genetic universe ({len(U):,} genes) with each tier (cumulative: strict; intermediate + strict; any tier including loose). Bars, hypergeometric probability of each overlap (dark grey, central 95%; light grey, outside); dashed line, expected overlap; diamond, observed; numbers, observed vs expected and one-sided hypergeometric P: {ovs}. No tier showed significant enrichment.
**(d)** Stromal skew of intermediate + strict genes in the integrated atlas. Upper half, gene level: fraction of {num['n_genes']} genes whose most specific cell type is stromal versus 5,000 random gene sets matched on mean-expression decile ({num['gene_obs']*100:.1f}% vs null mean {num['gene_null']*100:.1f}%, P = {pf(num['gene_p'])}). Lower half (mirrored), locus level: mean within-locus stromal fraction across {num['n_loci']} 1-Mb loci versus 5,000 whole-locus permutations ({num['locus_obs']*100:.1f}% vs {num['locus_null']*100:.1f}%, P = {pf(num['locus_p'])}, the permutation floor). Grey, null histogram (% of draws); green line, diamond and number, observed; dashed line, null 95th percentile; one-sided empirical P = (1 + #null ≥ observed)/5,001.
**(e)** The same test in four single-dataset references at gene and locus level (ridgelines). Grey density, 5,000 null draws; dashed tick, null 95th percentile; diamond, observed (filled, P < 0.05; open, P ≥ 0.05); numbers, one-sided empirical P (bold, P < 0.05). Gene / locus level: {eps}.
**(f)** Robustness map as a bubble heatmap: rows, gene-set definitions; columns, references, each split into gene-level (G) and locus-level (L) tests. Colour, observed minus null-mean stromal fraction (orange, stromal excess; berry, immune excess); bubble size, −log10 one-sided P for stromal excess (key, P = 0.05, 0.01, 0.001); black outline, P < 0.05 (unadjusted). Genes / 1-Mb loci in the integrated atlas: {fn}. The skew is carried by AAAgen-derived sets (intermediate + strict, MAGMA Bonferroni). It is not robust for the strict tier ({int(it.loc['strict','n_genes'])} of its {n_strict} genes are in the atlas; integrated P = {pf(num['strict_gene_p'])} gene level, {pf(num['strict_locus_p'])} locus level) or for FinnGen-derived sets (FinnGen FDR < 0.05, locus P = {pf(num['finn_locus_p'])}). Published signature genes do not differ from expression-matched random genes ({num['sig_gene_obs']*100:.1f}% vs {num['sig_gene_null']*100:.1f}%). No CPM filter; all loci retained (CPM ≥ 1 sensitivity analysis, Supplementary Fig. S4f).
**(g)** MAGMA gene-property analysis of cell-type specificity (12 atlas cell types, conditioned on mean expression; one-sided): bar length = −log10 P; filled, AAAgen; open, FinnGen; bar colour, cell type (stromal, orange–brown; immune, berry–violet). Dotted line, nominal P = 0.05; dashed line, Bonferroni (0.05/12). {n_nom_a} AAAgen cell types are nominally significant (endothelial {pf(ma.loc['Endothelial','P'])}, fibroblast {pf(ma.loc['Fibroblast','P'])}, SMC {pf(ma.loc['SMC','P'])}) and none survives Bonferroni. Effect estimates, Supplementary Fig. S4e.
"""
src(pd.DataFrame([num]).T.reset_index().rename(columns={"index": "quantity", 0: "value"}), P4 + "numbers")
notes = ["Primary panel d (mirrored null histograms, largest panel); one radial panel (a).",
         "Families: a radial (circos); b lollipop; c distribution (hypergeometric PMF ridges); d distribution (mirrored histogram, hero); e distribution (ridgelines); f bubble heatmap; g bar.",
         "The atlas cell-type ring reproduces the analysis05 gene-level rule; its stromal fraction equals the panel-d observed value (checked)."]
audit = finalize(cv, STEM, row_groups=[["a", "b"], ["d", "e"], ["f", "g"]], col_groups=[["a", "d", "f"], ["b", "c"], ["e", "g"]],
                 legend_md=legend, notes=notes, extra={"number_mismatches": mism})
tar_sources(STEM, P4)
report(audit); print("mism", mism)
print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in num.items()})
