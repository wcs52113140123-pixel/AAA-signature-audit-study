"""figS4_publication_supporting.py — Supplementary Fig. S4 (publication): banners removed, interlocking mosaic, panel d now carries the
AAAgen-vs-FinnGen gene-level scatter moved from publication Fig. 4a (the publication linear Manhattan is superseded by the circos in publication Fig. 4a).
Derived from scripts/figure_inputs/ed_f456_supporting.py (same data, same statistics). Original description:
(publication):
(1) within-AAA composition vs ILT / TAWSS / strain in GSE165470 (exploratory, 10 sections from 4 patients);
(2) SMC fraction vs rupture in GSE98278 is deconvolution-method dependent and batch-confounded (eAAA = GSE57691 re-deposit);
(3) MAGMA gene-level and cell-type detail; (4) symbol harmonisation and CPM-filter details for the compartment analysis.
Inputs: processed/deconv_nnls_props.csv, processed/audit/deconv_bayesprism_props.csv, processed/audit/composition_within_aaa.csv,
processed/{GSE165470,GSE98278}.rds phenotypes (exported to processed/figure_inputs/ed_data_*_pheno.csv), processed/genetics/*,
processed/scrna/symbol_harmonization_map.csv, processed/genetics/phase2/*. Env: python."""
import json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from panels_common import *

setup()
G = ROOT + "processed/genetics/"
dn = pd.read_csv(ROOT + "processed/deconv_nnls_props.csv"); db = pd.read_csv(ROOT + "processed/audit/deconv_bayesprism_props.csv")
cw = pd.read_csv(ROOT + "processed/audit/composition_within_aaa.csv")
ph1 = pd.read_csv(FIG_INPUTS + "ed_data_GSE165470_pheno.csv"); ph2 = pd.read_csv(FIG_INPUTS + "ed_data_GSE98278_pheno.csv")
gs = pd.read_csv(G + "gene_genetic_support.csv", low_memory=False)
def read_gsa(f):
    rows = [l.split() for l in open(f) if not l.startswith("#")]
    d = pd.DataFrame(rows[1:], columns=rows[0]); d = d[d.VARIABLE != "avg_expr"].copy()
    for c in ["BETA", "SE", "P"]: d[c] = d[c].astype(float)
    return d.set_index("VARIABLE")
mca = read_gsa(G + "celltype/aaagen_celltype.gsa.out"); mcf = read_gsa(G + "celltype/finngen_celltype.gsa.out")
hm = pd.read_csv(G + "phase2/genetic_symbol_harmonisation.csv"); smap = pd.read_csv(ROOT + "processed/scrna/symbol_harmonization_map.csv")
rsn = pd.read_csv(G + "phase2/reference_symbols_not_current.csv"); flow = pd.read_csv(G + "phase2/analysis05_gene_count_flow.csv")
k5 = pd.read_csv(G + "phase2/analysis05_compartment_locus_exprmatched.csv")

STEM = "figS4_publication_supporting"; PS = "figS4_"
RED = SEM["defect"]
def red(artist, tag): artist.set_gid("defect_" + tag); return artist
H = 136; cv = Canvas(H); fig = cv.fig
num = {}

# ------------------------------------------------------------------ a: GSE165470 small multiples
x0, t0, w0, _ = cv.panel("a", 0, 0, 124, 40, "GSE165470: SMC fraction vs biomechanics"); SH = 40
PSHAPE = {"Patient 1": "o", "Patient 4": "s", "Patient 5": "^", "Patient 7": "D"}
VARS = [("ilt_thickness", "ILT thickness (mm)"), ("tawss", "TAWSS (Pa)"), ("strain", "Wall strain")]
L = 10; gap = 6.5; sw = (w0 - L - 1.0 - 2 * gap - 19) / 3; a_axes = []; asrc = []
for j, (v, lab) in enumerate(VARS):
    ax = cv.rect(x0 + L + j * (sw + gap), t0 + 6.5, sw, SH - 6.5 - 7.3); a_axes.append(ax)
    for meth, dd, filled in [("NNLS", dn, True), ("BayesPrism", db, False)]:
        q = dd[dd.cohort == "GSE165470"].merge(ph1[["sample", "patient", "strain", "ilt_thickness", "tawss"]], on="sample")
        for pt, mk in PSHAPE.items():
            qq = q[q.patient == pt]
            ax.scatter(qq[v], qq.SMC, s=16, marker=mk, facecolors=SEM["smc"] if filled else "white", edgecolors=SEM["smc"] if not filled else "black",
                       linewidths=0.4 if filled else 0.8, zorder=3 if filled else 2)
        rho = spearmanr(q[v], q.SMC).statistic
        row = cw[(cw.method == ("nnls" if meth == "NNLS" else "bayesprism")) & (cw.task == f"SMC_vs_{v}_GSE165470")].iloc[0]
        assert abs(row.auc_lowSMC - rho) < 1e-6
        asrc.append(q.assign(method=meth)[["method", "sample", "patient", v, "SMC"]].rename(columns={v: "value"}).assign(variable=v, spearman_rho=rho, p=row.p_SMC))
        num[f"rho_{v}_{meth}"] = rho
    if v == "ilt_thickness": ax.set_xscale("log"); ax.set_xticks([2, 5, 10, 20]); ax.set_xticklabels(["2", "5", "10", "20"]); ax.xaxis.set_minor_formatter(plt.NullFormatter())
    ax.set_xlabel(lab); ax.set_ylim(-0.02, 0.58)
    if j == 0: ax.set_ylabel("Deconvolved SMC fraction")
    ax.set_title(lab.split(" (")[0], fontsize=FONT["small"])
lax = cv.rect(x0 + w0 - 18, t0 + 8, 18, SH - 16); lax.axis("off")
hs = [Line2D([], [], marker=mk, ls="", ms=3.4, mfc=SEM["axis"], mec="none", label=pt) for pt, mk in PSHAPE.items()]
hs += [Line2D([], [], marker="o", ls="", ms=3.4, mfc=SEM["smc"], mec="black", mew=0.4, label="NNLS"),
       Line2D([], [], marker="o", ls="", ms=3.4, mfc="white", mec=SEM["smc"], mew=0.8, label="BayesPrism")]
lax.legend(handles=hs, loc="upper left", fontsize=FONT["tick"], handletextpad=0.2, labelspacing=0.45, borderaxespad=0)
src(pd.concat(asrc), PS + "a_GSE165470_biomechanics")

# ------------------------------------------------------------------ b: GSE98278 per-sample SMC fraction
cv.panel("b", 127, 0, 53, 40, "GSE98278: SMC fraction by group"); ax = cv.rect(137, 5.0, 42, 27.5)
bsrc = []; rj = np.random.default_rng(11)
for k, (meth, dd, filled) in enumerate([("NNLS", dn, True), ("BayesPrism", db, False)]):
    q = dd[dd.cohort == "GSE98278"].merge(ph2[["sample", "subgroup"]], on="sample")
    for i, grp in enumerate(["eAAA", "rAAA"]):
        qq = q[q.group == grp]; xc = k * 2.6 + i
        large = qq.subgroup.str.startswith("large").values
        xs = xc + rj.uniform(-0.2, 0.2, len(qq))
        ax.scatter(xs[~large], qq.SMC[~large], s=9, marker="o", facecolors=SEM["smc"] if filled else "white", edgecolors="none" if filled else SEM["smc"], linewidths=0.7)
        ax.scatter(xs[large], qq.SMC[large], s=11, marker="s", facecolors=SEM["smc"] if filled else "white", edgecolors="black" if filled else SEM["smc"], linewidths=0.5 if filled else 0.7)
        ax.hlines(qq.SMC.median(), xc - 0.3, xc + 0.3, color=SEM["ink"], lw=0.9)
        bsrc.append(qq.assign(method=meth)[["method", "sample", "group", "subgroup", "SMC", "immune"]])
    group_label(ax, k * 2.6 - 0.3, k * 2.6 + 1.3, 0.30, meth, fs=FONT["small"])
ax.set_xticks([0, 1, 2.6, 3.6]); ax.set_xticklabels([f"eAAA\n(31)", "rAAA\n(17)"] * 2, linespacing=1.15)
ymx = pd.concat(bsrc).SMC.max() * 1.12
ax.set_xlim(-0.6, 4.2); ax.set_ylim(-0.01, ymx); ax.set_ylabel("Deconvolved SMC fraction")


B = pd.concat(bsrc); src(B, PS + "b_GSE98278_smc_fraction")

# ------------------------------------------------------------------ c: rupture AUCs NNLS vs BayesPrism
cv.panel("c", 0, 43, 48, 47, "Rupture AUC depends on method"); ax = cv.rect(10.5, 48.5, 35.5, 34.5)
rows = []
for meth in ["NNLS", "BayesPrism"]:
    q = B[B.method == meth]
    for subset, m in [("All (31 vs 17)", np.ones(len(q), bool)), ("Large AAA only", q.subgroup.str.startswith("large").values)]:
        qq = q[m]; y = (qq.group == "rAAA").astype(int)
        rows.append(dict(method=meth, subset=subset, n_eAAA=int((y == 0).sum()), n_rAAA=int(y.sum()), auc_lowSMC=roc_auc_score(y, -qq.SMC),
                         auc_highImmune=roc_auc_score(y, qq.immune)))
R = pd.DataFrame(rows); R.loc[R.subset == "Large AAA only", "subset"] = [f"Large only ({a} vs {b})" for a, b in zip(R[R.subset == "Large AAA only"].n_eAAA, R[R.subset == "Large AAA only"].n_rAAA)]
for r in R.itertuples(): num[f"rupture_{r.method}_{r.subset[:3]}"] = r.auc_lowSMC
ax.axhline(0.5, color=SEM["null_q95"], lw=0.6, ls=(0, (3, 2)), zorder=0)
for k_, sub in enumerate(R.subset.unique()):
    q_ = R[R.subset == sub].set_index("method")
    yv = [q_.loc["NNLS", "auc_lowSMC"], q_.loc["BayesPrism", "auc_lowSMC"]]
    ax.plot([0, 1], yv, color=SEM["ink"] if k_ == 0 else SEM["null"], lw=1.1, ls="-" if k_ == 0 else (0, (3, 1.5)), zorder=1)
    ax.scatter([0], [yv[0]], s=22, c=SEM["smc"], edgecolors="black", linewidths=0.4, zorder=3)
    ax.scatter([1], [yv[1]], s=22, facecolors="white", edgecolors=SEM["smc"], linewidths=0.9, zorder=3)
    ax.text(-0.09, yv[0], f"{yv[0]:.3f}", ha="right", va="center", fontsize=5.3)
    ax.text(1.09, yv[1], f"{yv[1]:.3f} {'all' if k_ == 0 else 'large'}", ha="left", va="center", fontsize=5.3,
            color=SEM["ink"] if k_ == 0 else SEM["axis"])
ax.set_xticks([0, 1]); ax.set_xticklabels(["NNLS", "BayesPrism"]); ax.set_xlim(-0.55, 1.85); ax.set_ylim(0.38, 0.92)
ax.set_ylabel("AUC, low SMC \u2192 rupture")
src(R, PS + "c_rupture_auc")

# ------------------------------------------------------------------ d: MAGMA Manhattan (AAAgen)
cv.panel("d", 51, 43, 62, 47, "AAAgen discovery vs FinnGen")
ax = cv.rect(61, 48.5, 50, 34.5)
hm2 = hm[["symbol", "entrez", "symbol_harmonised"]]
Gx = gs.merge(hm2, on=["symbol", "entrez"], how="left"); Gx["sym_h"] = Gx.symbol_harmonised.fillna(Gx.symbol); Gx = Gx.drop_duplicates("sym_h")
d = Gx[Gx.magma_p_aaagen.notna() & Gx.magma_p_finngen.notna()].copy()
d["xa"] = -np.log10(d.magma_p_aaagen); d["yf"] = -np.log10(d.magma_p_finngen)
n_test = int(gs.magma_p_aaagen.notna().sum()); bonf = 0.05 / n_test
bg = d[~d.support_tier.isin(["strict", "intermediate"])]
ax.hexbin(bg.xa, bg.yf, gridsize=(40, 20), bins="log", cmap=CMAP_GREY, mincnt=1, linewidths=0, extent=(0, 23, 0, 10))
for t_, s_, ec in [("intermediate", 5, "none"), ("strict", 12, "black")]:
    q = d[d.support_tier == t_]
    ax.scatter(q.xa, q.yf, s=s_, c=SEM["gen_strict"] if t_ == "strict" else SEM["gen_intermediate"], edgecolors=ec, linewidths=0.4 if ec == "black" else 0, zorder=3)
ax.axvline(-np.log10(bonf), color=SEM["null_q95"], lw=0.6, ls="--")
ax.axhline(-np.log10(0.05), color=SEM["null_q95"], lw=0.6, ls=":")
ax.text(14.5, 8.4, "Strict", color=SEM["gen_strict"], fontsize=5.5, fontweight="bold")
ax.text(14.5, 7.4, "Intermediate", color=SEM["gen_intermediate"], fontsize=5.5, fontweight="bold")
ax.set_xlim(0, 23); ax.set_ylim(0, 10)
ax.set_xlabel("AAAgen MAGMA \u2212log10 P"); ax.set_ylabel("FinnGen R13 \u2212log10 P")
src(d[["sym_h", "magma_p_aaagen", "magma_p_finngen", "support_tier"]].rename(columns={"sym_h": "symbol"}), PS + "d_aaagen_vs_finngen")
num.update(n_scatter=len(d), n_strict_sc=int((d.support_tier == "strict").sum()), n_int_sc=int((d.support_tier == "intermediate").sum()))
m = d

# ------------------------------------------------------------------ e: MAGMA cell-type betas
cv.panel("e", 116, 43, 64, 47, "Cell-type MAGMA effects"); ax = cv.rect(135, 48.5, 43.5, 34.5)
order = ["SMC", "Fibroblast", "Pericyte", "Endothelial", "Macrophage_Mono", "DC", "Neutrophil", "Mast", "T", "NK", "B", "Plasma"]
yy = np.arange(len(order))[::-1]
for k, (dd, filled) in enumerate([(mca, True), (mcf, False)]):
    d = dd.loc[order]; y = yy + (0.15 if filled else -0.15)
    ax.hlines(y, d.BETA - 1.96 * d.SE, d.BETA + 1.96 * d.SE, color=[CELL[c] for c in order], lw=0.8)
    ax.scatter(d.BETA, y, s=12, facecolors=[CELL[c] for c in order] if filled else "white", edgecolors="black" if filled else [CELL[c] for c in order],
               linewidths=0.4 if filled else 0.8, zorder=3)
ax.axvline(0, color=SEM["null_q95"], lw=0.6, ls="--")
ax.set_yticks(yy); ax.set_yticklabels([c.replace("_", "/") for c in order]); ax.set_ylim(-0.7, len(order) - 0.3)
ax.set_xlabel("MAGMA cell-type \u03b2 (95% CI)")
ax.legend(handles=[Line2D([], [], marker="o", ls="", ms=3.2, mfc=SEM["axis"], mec="black", mew=0.4, label="AAAgen"),
                   Line2D([], [], marker="o", ls="", ms=3.2, mfc="white", mec=SEM["axis"], mew=0.8, label="FinnGen")],
          loc="upper left", fontsize=FONT["tick"], handletextpad=0.1, borderaxespad=0.1)

src(pd.concat([mca.loc[order].assign(gwas="AAAgen"), mcf.loc[order].assign(gwas="FinnGen")]).reset_index(), PS + "e_magma_celltype_beta")

# ------------------------------------------------------------------ f: harmonisation counts
cv.panel("g", 107, 92, 73, 44, "Single-cell symbol status"); ax = cv.rect(107, 97.5, 73, 37.0)
t = hm[hm.support_tier.isin(["strict", "intermediate"])]
n_upd = int((hm.symbol_harmonised.notna() & (hm.symbol_harmonised != hm.symbol)).sum())
n_resc = int(((~t.in_ref_raw) & t.in_ref_harmonised).sum()); n_abs = int((~t.in_ref_harmonised).sum())
st = smap.status.value_counts()
F = pd.DataFrame([("Genetic table: symbols updated", n_upd, "genetics"), ("Tiered genes rescued", n_resc, "genetics"),
                  ("Tiered genes absent from atlas", n_abs, "genetics"), ("scRNA: current HGNC", int(st.get("current", 0)), "scrna"),
                  ("scRNA: unique alias updated", int(st.get("alias_unique", 0)), "scrna"), ("scRNA: unmapped (clone/lncRNA)", int(st.get("unmapped", 0)), "scrna"),
                  ("scRNA: split genes merged", int(smap.merged_into_existing.sum()), "scrna"), ("Reference rows not current HGNC", len(rsn), "scrna")],
                 columns=["item", "n", "source"])
cur, unm, ali, mrg = int(st.get("current", 0)), int(st.get("unmapped", 0)), int(st.get("alias_unique", 0)), int(smap.merged_into_existing.sum())
assert cur + unm + ali == len(smap) and smap[smap.merged_into_existing].status.eq("alias_unique").all()
TW, TH = 73.0, 37.0; tot = cur + unm + ali
wl = TW * cur / tot; hr_u = TH * unm / (unm + ali)
ax.add_patch(Rectangle((0, 0), wl - 0.4, TH, fc=SEM["null_band"], ec="none"))
ax.add_patch(Rectangle((wl, TH - hr_u + 0.4), TW - wl, hr_u - 0.4, fc=SEM["null"], ec="none"))
ax.add_patch(Rectangle((wl, 0), TW - wl, TH - hr_u, fc=SEM["axis"], ec="none"))
wm = (TW - wl) * mrg / ali
red(ax.add_patch(Rectangle((wl, 0), wm, TH - hr_u, fc=RED, ec="none")), "split")
ax.text(wl / 2, TH / 2 + 2.0, "Current HGNC", ha="center", va="center", fontsize=6.0)
ax.text(wl / 2, TH / 2 - 2.0, f"{cur:,}", ha="center", va="center", fontsize=6.5, fontweight="bold")
ax.text(wl + (TW - wl) / 2, TH - hr_u / 2 + 2.0, "Unmapped", ha="center", va="center", fontsize=6.0, color="white")
ax.text(wl + (TW - wl) / 2, TH - hr_u / 2 - 2.0, f"{unm:,}", ha="center", va="center", fontsize=6.5, color="white", fontweight="bold")
red(ax.text(wl + wm / 2, (TH - hr_u) / 2, f"{mrg} split", ha="center", va="center", fontsize=5.5, color="white", fontweight="bold"), "label")
ax.text(wl - 1.4, (TH - hr_u) / 2, f"Alias updated {ali:,} \u2192", ha="right", va="center", fontsize=5.5)
ax.set_xlim(0, TW); ax.set_ylim(0, TH); ax.axis("off")
src(F, PS + "g_harmonisation_counts")
num.update(n_upd=n_upd, n_resc=n_resc, n_abs=n_abs, n_split=int(smap.merged_into_existing.sum()), n_ref_noncurrent=len(rsn))

# ------------------------------------------------------------------ g: CPM filter: gene counts and stromal fraction
cv.panel("f", 0, 92, 104, 44, "CPM filter leaves skew unchanged"); ax = cv.rect(31, 96.5, 71, 30.5)
SETS = [("intermediate+strict", "Intermediate + strict"), ("MAGMA_bonf_AAAgen", "MAGMA Bonferroni"), ("strict", "Strict"),
        ("FinnGen_FDR05", "FinnGen FDR < 0.05"), ("published_signature_genes", "Published signature genes")]
gsrc = []; yy = np.arange(len(SETS))[::-1]
for (s_, lab), yv in zip(SETS, yy):
    for cpm, dy, filled in [(False, 0.19, True), (True, -0.19, False)]:
        r = k5[(k5.reference == "integrated_atlas") & (k5.gene_set == s_) & (k5.exclusion == "none") & (k5.cpm_filter_ge1 == cpm)].iloc[0]
        ax.hlines(yv + dy, max(r.exprmatched_null_q025, 0.3), min(r.exprmatched_null_q975, 1.1), color=SEM["null_band"], lw=3.2)
        ax.scatter(r.exprmatched_null_frac, yv + dy, marker="|", s=25, c=SEM["null_q95"], linewidths=0.8)
        cc = SEM["signature"] if s_ == "published_signature_genes" else SEM["gen_strict"]
        ax.scatter(r.frac_stromal, yv + dy, s=16, facecolors=cc if filled else "white", edgecolors="black" if filled else cc, linewidths=0.4 if filled else 0.9, zorder=3)
        ax.text(0.80, yv + dy, fmt_p(r.exprmatched_p_stromal), va="center", fontsize=5.3)
        gsrc.append(dict(gene_set=s_, cpm_filter_ge1=cpm, n_genes=r.n_genes, frac_stromal=r.frac_stromal, null_mean=r.exprmatched_null_frac,
                         null_q025=r.exprmatched_null_q025, null_q975=r.exprmatched_null_q975, p_stromal=r.exprmatched_p_stromal))
ax.set_yticks(yy); ax.set_yticklabels([l for _, l in SETS]); ax.set_xlim(0.3, 1.1); ax.set_xticks([0.3, 0.4, 0.5, 0.6, 0.7])
ax.set_ylim(-0.55, len(SETS) - 0.45); ax.set_xlabel("Stromal-specific fraction (gene level)")

src(pd.DataFrame(gsrc), PS + "f_cpm_filter")

expect = {"rho_ilt_thickness_NNLS": -0.879, "rho_tawss_NNLS": 0.711, "rupture_NNLS_All": 0.835, "rupture_BayesPrism_All": 0.674,
          "rupture_NNLS_Lar": 0.794, "rupture_BayesPrism_Lar": 0.460, "n_upd": 1150, "n_resc": 4, "n_abs": 7, "n_split": 865, "n_ref_noncurrent": 9129}
mism = []
for k, v in expect.items():
    dec = len(repr(v).split(".")[1]) if "." in repr(v) else 0
    if round(num[k], dec) != round(v, dec): mism.append(f"ED {k}: data {num[k]} vs source {v}")
resc_names = ", ".join(t[(~t.in_ref_raw) & t.in_ref_harmonised].symbol_harmonised.astype(str))
json.dump({"numbers": num, "values_checked": expect, "mismatches": mism}, open(OUTD + STEM + ".numbers.json", "w"), indent=1, default=float)
gi = k5[(k5.reference == "integrated_atlas") & (k5.gene_set == "intermediate+strict") & (k5.exclusion == "none")].set_index("cpm_filter_ge1")
src(pd.DataFrame([num]).T.reset_index().rename(columns={"index": "quantity", 0: "value"}), PS + "numbers")
A_ = pd.concat(asrc).drop_duplicates(["method", "variable"]).set_index(["variable", "method"])
rhos = "; ".join(f"{lab_} {A_.loc[(v_, 'NNLS'), 'spearman_rho']:+.2f} (P = {A_.loc[(v_, 'NNLS'), 'p']:.3f}) / {A_.loc[(v_, 'BayesPrism'), 'spearman_rho']:+.2f} (P = {A_.loc[(v_, 'BayesPrism'), 'p']:.3f})"
                 for v_, lab_ in [("ilt_thickness", "ILT"), ("tawss", "TAWSS"), ("strain", "strain")]).replace("+-", "\u2212").replace(" -", " \u2212")
G_ = pd.DataFrame(gsrc)
cpms = "; ".join(f"{dict(SETS)[r_.gene_set]} {int(r_.n_genes)} genes, {r_.frac_stromal*100:.1f}%, {fmt_p(r_.p_stromal)}{' (filter)' if r_.cpm_filter_ge1 else ''}" for r_ in G_.itertuples())
legend = f"""# Supplementary Figure S4. Supporting analyses for Figs 4–6.

**(a)** GSE165470 (supporting; {len(ph1)} wall sections from {ph1.patient.nunique()} patients, so sections are not independent): deconvolved SMC fraction vs intraluminal-thrombus (ILT) thickness (log axis), time-averaged wall shear stress (TAWSS) and wall strain. Shape, patient; filled, NNLS; open, BayesPrism. Spearman ρ with unadjusted P, NNLS / BayesPrism: {rhos}. No adjustment for multiple testing or patient clustering; descriptive.
**(b)** GSE98278: per-sample SMC fraction for elective (eAAA, n = 31) and ruptured AAA (rAAA, n = 17) with NNLS (filled) and BayesPrism (open); squares, large AAA; line, median. The eAAA arrays are re-deposited GSE57691 hybridisations (Fig. 5a) and the rAAA arrays were generated separately, so the contrast is confounded with batch.
**(c)** AUC of low SMC fraction for rupture by deconvolution method (slope chart; filled, NNLS; open, BayesPrism; solid, all samples, {int(R.n_eAAA.iloc[0])} vs {int(R.n_rAAA.iloc[0])}; dashed, large AAA only, {int(R.n_eAAA.iloc[1])} vs {int(R.n_rAAA.iloc[1])}; dashed horizontal line, chance): NNLS {num['rupture_NNLS_All']:.3f} vs BayesPrism {num['rupture_BayesPrism_All']:.3f} overall; large only {num['rupture_NNLS_Lar']:.3f} vs {num['rupture_BayesPrism_Lar']:.3f}.
**(d)** Gene-level MAGMA evidence in the AAAgen discovery meta-analysis (x) and the independent FinnGen R13 replication (y) for {num['n_scatter']:,} genes (unique HGNC-harmonised symbols with results in both analyses; MAGMA tested {n_test:,} AAAgen genes, which collapse to {len(Gx[Gx.magma_p_aaagen.notna()]):,} unique harmonised symbols; grey hexbins, log count). Overlaid: strict tier ({num['n_strict_sc']} genes; dark green, black edge) and intermediate tier ({num['n_int_sc']} genes; light green). Dashed line, AAAgen Bonferroni threshold (0.05/{n_test:,}, all MAGMA-tested genes, as in Fig. 4a); dotted line, FinnGen P = 0.05. The genome-wide view of the same statistics is the circos in Fig. 4a.
**(e)** MAGMA gene-property analysis of atlas cell-type specificity, conditioned on mean expression: β ± 1.96 SE for AAAgen (filled) and FinnGen (open); none survives Bonferroni correction (Fig. 4g).
**(f)** Gene-level stromal fraction (dot) vs expression-matched null (bar, 95% range; tick, mean) in the integrated atlas without (filled, upper) and with (open, lower) a CPM ≥ 1 filter; numbers, one-sided P. {cpms}. The main analyses use no CPM filter.
**(g)** Status of the {len(smap):,} input symbols of the single-cell atlas (treemap; area ∝ symbols; parts of a whole): current HGNC {cur:,}; unique alias updated to current HGNC {ali:,}, of which {mrg} genes (red) had been split by a symbol-keyed merge into dataset-exclusive columns and are merged here; unmapped (mainly clone and lncRNA identifiers) {unm:,}. Genetic table: {n_upd:,} symbols updated to current HGNC, rescuing {n_resc} tiered genes ({resc_names}); {n_abs} tiered genes remain absent from the atlas; {len(rsn):,} reference rows are not current HGNC symbols.
"""
audit = finalize(cv, STEM, row_groups=[["a", "b"], ["c", "d", "e"], ["f", "g"]], col_groups=[["a", "c", "f"]],
                 comparable=[("S4a_biomech", a_axes, ["a1", "a2", "a3"], {"row_groups": [["a1", "a2", "a3"]]})], legend_md=legend,
                 extra={"number_mismatches": mism}, notes=["publication: section banners removed; panel d replaced (publication linear Manhattan -> AAAgen vs FinnGen hexbin scatter from publication Fig. 4a)."])
tar_sources(STEM, PS)
report(audit); print("mism", mism, resc_names)
