"""fig5_publication_integrity.py — Main Fig. 5 (publication redesign). Same claims and panel letters as publication Fig. 5.
a bipartite matching of GSE98278 arrays to GSE57691 AAA arrays with aligned best-r and gap tracks (hero);
b alluvial of the 19 papers using both series; c XIST-RPS4Y1 scatter with marginal densities; d raincloud of the
label-free donor-overlap test; e detection curves of the marker screen; f radial spokes of GSE183464 RPS4Y1 percentiles;
g tile matrix of the sex-label swap simulation; h epithelial-contamination donuts; i GSE205071 per-sample ranges;
j alluvial of the symbol split; k chord diagram of train/validation splits across the corpus with exposure bars.
Inputs (all read here): processed/audit/phase2/{analysis15_GSE98278_best_GSE57691_partner.csv, analysis15/analysis15_sample_pair_correlations.csv.gz,
gse98278_57691_exposure.csv, analysis15_marker_qc_real_cohorts.csv, analysis15_sex_qc_by_cohort.csv, analysis15_marker_sanity_misalignment_simulation.csv,
analysis15_sex_label_swap_simulation.csv, followup2_sex_label_swap_recorded.csv, analysis15_label_free_donor_overlap_corrcriterion.json},
processed/figdata/{fig3_sexgene_percentiles.csv, fig3_symbol_split.csv}, processed/scrna/{symbol_harmonization_map.csv, genes_reference_absent.csv},
processed/figure_inputs/fig5_data/{label_free_draws.csv, epithelial_marker_fraction_by_library.csv, GSE205071_per_sample_distribution.csv},
meta/signature_atlas_full.csv. Env: python. Red #DC0000 only on artists with gid 'defect*'."""
import json, re, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collections import Counter
import numpy as np, pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from panels_common import *

setup()
A = ROOT + "processed/audit/phase2/"; FD = FIG_INPUTS + "fig5_data/"
STEM = "fig5_publication_integrity"; P5 = "fig5_"
RED = SEM["defect"]
bp = pd.read_csv(A + "analysis15_GSE98278_best_GSE57691_partner.csv")
pcor = pd.read_csv(A + "analysis15/analysis15_sample_pair_correlations.csv.gz")
ex = pd.read_csv(A + "gse98278_57691_exposure.csv")
mq = pd.read_csv(A + "analysis15_marker_qc_real_cohorts.csv").set_index("cohort")
sq = pd.read_csv(A + "analysis15_sex_qc_by_cohort.csv").set_index("cohort")
mis = pd.read_csv(A + "analysis15_marker_sanity_misalignment_simulation.csv")
sw1 = pd.read_csv(A + "analysis15_sex_label_swap_simulation.csv"); sw2 = pd.read_csv(A + "followup2_sex_label_swap_recorded.csv")
lfj = json.load(open(A + "analysis15_label_free_donor_overlap_corrcriterion.json"))
lfd = pd.read_csv(FD + "label_free_draws.csv")
sx = pd.read_csv(ROOT + "processed/figdata/fig3_sexgene_percentiles.csv")
ssp = pd.read_csv(ROOT + "processed/figdata/fig3_symbol_split.csv")
hmap = pd.read_csv(ROOT + "processed/scrna/symbol_harmonization_map.csv"); gabs = pd.read_csv(ROOT + "processed/scrna/genes_reference_absent.csv")
epi = pd.read_csv(FD + "epithelial_marker_fraction_by_library.csv")
g205 = pd.read_csv(FD + "GSE205071_per_sample_distribution.csv")
sa = pd.read_csv(ROOT + "meta/signature_atlas_full.csv"); el = sa[sa.eligible == "yes"].copy()
def gses(s): return sorted(set(re.findall(r"GSE\d+", s))) if isinstance(s, str) else []
el["tr"] = el.training_datasets.map(gses); el["va"] = el.validation_datasets.map(gses)
el["all"] = [sorted(set(a) | set(b)) for a, b in zip(el.tr, el.va)]
def uses(row, gse, fields=("training_datasets", "validation_datasets")):
    return any(isinstance(row[f], str) and gse in row[f] for f in fields)
n_use = {gs: int(el.apply(lambda r: uses(r, gs), axis=1).sum()) for gs in ["GSE57691", "GSE98278", "GSE47472", "GSE183464", "GSE166676", "GSE205071"]}
n_both = int(el.apply(lambda r: uses(r, "GSE57691") and uses(r, "GSE98278"), axis=1).sum())
n_split = int(el.apply(lambda r: (uses(r, "GSE57691", ("training_datasets",)) and uses(r, "GSE47472", ("validation_datasets",))) or
                       (uses(r, "GSE47472", ("training_datasets",)) and uses(r, "GSE57691", ("validation_datasets",))), axis=1).sum())
def pf(p): return f"{p:.2g}" if p < 0.1 else f"{p:.2f}"
def red(artist, tag):
    for a_ in (artist.patches if hasattr(artist, "patches") and not hasattr(artist, "set_gid") else [artist]): a_.set_gid("defect_" + tag)
    return artist

H = 159; cv = Canvas(H); fig = cv.fig; cv2 = Canvas(118)

# ===================================================================================== a: bipartite hero
e_, r_ = bp[bp.group == "eAAA"].copy(), bp[bp.group == "rAAA"].copy()
wmax = {c: pcor[(pcor.cohort_a == c) & (pcor.cohort_b == c)].r.max() for c in ["GSE57691", "GSE98278"]}
cv.panel("a", 0, 0, 64, 100, f"{len(e_)} elective arrays match GSE57691")
TOPa, BOTa = 11.5, 93.0
e_ = e_.sort_values("best", ascending=False).reset_index(drop=True); r_ = r_.sort_values("best", ascending=False).reset_index(drop=True)
nL = len(e_) + len(r_) + 2                      # 2 empty rows between groups
rowh = (BOTa - TOPa) / nL
yL = {}
for i, s in enumerate(e_.sample_b): yL[s] = i
for i, s in enumerate(r_.sample_b): yL[s] = len(e_) + 2 + i
g57 = {}
for c, sc_, gc_ in [("cohort_a", "sample_a", "group_a"), ("cohort_b", "sample_b", "group_b")]:
    q = pcor[pcor[c] == "GSE57691"]
    for s, gg in zip(q[sc_], q[gc_]): g57[s] = gg
partners = list(e_.partner)
GORD = {"AAA": 0, "AOD": 1, "Control": 2}
rest = sorted([s for s in g57 if s not in set(partners)], key=lambda s_: (GORD[g57[s_]], s_))
order57 = partners + rest
n57 = {gg: sum(1 for v in g57.values() if v == gg) for gg in GORD}
# check: the stored table searched all GSE57691 arrays; eAAA statistics are unchanged when restricted to AAA arrays
xx_ = pcor[(pcor.cohort_a == "GSE57691") & (pcor.cohort_b == "GSE98278")]
chk = {}
for lab_, sub in [("all", xx_), ("aaa", xx_[xx_.group_a == "AAA"])]:
    rows_ = []
    for s_, q_ in sub.groupby("sample_b"):
        q_ = q_.sort_values("r", ascending=False); rows_.append((s_, q_.sample_a.iloc[0], q_.r.iloc[0], q_.r.iloc[0] - q_.r.iloc[1]))
    chk[lab_] = pd.DataFrame(rows_, columns=["sample_b", "p", "best", "gap"]).set_index("sample_b")
cm_ = bp.set_index("sample_b")
assert np.allclose(cm_.best, chk["all"].loc[cm_.index].best) and (cm_.partner == chk["all"].loc[cm_.index].p).all()
eA_ = chk["aaa"].loc[e_.sample_b]
aaa_only = dict(n_unique=int(eA_.p.nunique()), rmin=eA_.best.min(), rmax=eA_.best.max(), gapmin=eA_.gap.min(), gapmax=eA_.gap.max(),
                rAAA_gapmax=chk["aaa"].loc[r_.sample_b].gap.max())
yR = {s: i * (nL - 1) / (len(order57) - 1) for i, s in enumerate(order57)}
def yrow(v): return v          # row units; axes y inverted
# tracks
axr = cv.rect(8.0, TOPa, 20.0, BOTa - TOPa); axg = cv.rect(29.5, TOPa, 8.0, BOTa - TOPa); axb = cv.rect(39.0, TOPa, 21.0, BOTa - TOPa)
for ax_ in (axr, axg, axb): ax_.set_ylim(nL - 0.5, -0.5)
for i_, d_ in [(0, e_), (1, r_)]:
    ys = [yL[s] for s in d_.sample_b]
    if i_ == 0:
        red(axr.scatter(d_.best, ys, s=7, c=RED, edgecolors="none", zorder=3), "eAAA_r")
        red(axg.barh(ys, d_.gap, height=0.72, color=RED, lw=0), "eAAA_gap")
    else:
        axr.scatter(d_.best, ys, s=7, facecolors="white", edgecolors=SEM["axis"], linewidths=0.6, zorder=3)
        axg.barh(ys, d_.gap, height=0.72, color=SEM["axis"], lw=0)
axr.axvline(wmax["GSE57691"], color=SEM["null_q95"], lw=0.6, ls=(0, (3, 2)))
axr.axvline(0.99, color=SEM["null_q95"], lw=0.6, ls=(0, (1, 1.2)))
axr.set_xlim(0.76, 1.0); axr.set_xticks([0.8, 0.9, 1.0]); axr.set_xticklabels(["0.8", "0.9", ""])
axr.set_yticks([]); axr.spines["left"].set_visible(False)
axr.set_xlabel("Best-partner r", labelpad=1.5)
red(axr.text(0.764, len(e_) * 0.5, f"{e_.partner.nunique()}/{len(e_)}\nunique\npartners", fontsize=6.5, color=RED, va="center", ha="left",
             linespacing=1.3, fontweight="bold"), "label")
axg.set_xlim(0, 0.17); axg.set_xticks([0, 0.15]); axg.set_xticklabels(["0", "0.15"]); axg.set_yticks([]); axg.spines["left"].set_visible(False)
axg.set_xlabel("Gap", labelpad=1.5)
# bipartite links
axb.set_xlim(0, 1); axb.axis("off")
xL_, xR_ = 0.06, 0.94
for s, p in zip(r_.sample_b, r_.partner):
    band(axb, xL_, yL[s] - 0.04, yL[s] + 0.04, xR_, yR[p] - 0.04, yR[p] + 0.04, SEM["null"], alpha=0.9, z=1)
for s, p in zip(e_.sample_b, e_.partner):
    red(band(axb, xL_, yL[s] - 0.17, yL[s] + 0.17, xR_, yR[p] - 0.17, yR[p] + 0.17, RED, alpha=0.75, z=2), "pair")
for s in yL:
    isE = s in set(e_.sample_b)
    if isE: red(axb.scatter([xL_], [yL[s]], s=6, c=RED, edgecolors="none", zorder=4), "node")
    else: axb.scatter([xL_], [yL[s]], s=6, facecolors="white", edgecolors=SEM["axis"], linewidths=0.5, zorder=4)
MK57 = {"AAA": "o", "AOD": "s", "Control": "^"}
for s in order57:
    m_ = s in set(partners)
    axb.scatter([xR_], [yR[s]], s=6 if g57[s] == "AAA" else 5, marker=MK57[g57[s]], edgecolors=SEM["GSE57691"],
                facecolors=SEM["GSE57691"] if m_ else "white", linewidths=0.5, zorder=4)
for gg, mk in MK57.items():
    ys_g = [yR[s] for s in order57 if g57[s] == gg]
    axb.text(xR_ + 0.09, (min(ys_g) + max(ys_g)) / 2, gg, fontsize=5.2, va="center", ha="left",
             color=SEM["GSE57691"], rotation=90)
axb.text(xL_, -1.2, "GSE98278", ha="center", va="bottom", fontsize=5.5)
axb.text(xR_, -1.2, "GSE57691", ha="center", va="bottom", fontsize=5.5, color=SEM["GSE57691"])
# group brackets at the far left
bx = cv.rect(0, TOPa, 7.0, BOTa - TOPa); bx.set_ylim(nL - 0.5, -0.5); bx.set_xlim(0, 1); bx.axis("off")
red(bx.plot([0.88, 0.88], [-0.3, len(e_) - 0.7], color=RED, lw=1.0)[0], "bracket")
bx.plot([0.88, 0.88], [len(e_) + 2 - 0.3, nL - 0.7], color=SEM["axis"], lw=1.0)
red(bx.text(0.45, (len(e_) - 1) / 2, "eAAA", rotation=90, ha="center", va="center", fontsize=5.5, color=RED), "label")
bx.text(0.45, len(e_) + 2 + (len(r_) - 1) / 2, "rAAA", rotation=90, ha="center", va="center", fontsize=5.5, color=SEM["axis"])
a_axes = [axr, axg, axb]
src(bp.assign(within_GSE57691_max_r=wmax["GSE57691"], within_GSE98278_max_r=wmax["GSE98278"], row=bp.sample_b.map(yL),
              partner_row=bp.partner.map(yR)), P5 + "a_best_partner_bipartite")

# ===================================================================================== b: alluvial (19 papers)
ex = ex.copy()
ex["t57"] = ex.training_datasets.fillna("").str.contains("GSE57691"); ex["v57"] = ex.validation_datasets.fillna("").str.contains("GSE57691")
ex["t98"] = ex.training_datasets.fillna("").str.contains("GSE98278"); ex["v98"] = ex.validation_datasets.fillna("").str.contains("GSE98278")
assert ex.t57.all()
ex["s1"] = np.where(ex.v57, "Training + validation", "Training only")
ex["s2"] = np.where(ex.train_one_validate_other, "Validation use", "Training only")
ex["s3"] = np.where(ex.in_17_replicators, "Replicating", "Not replicating")
n_tv = int(ex.train_one_validate_other.sum()); n_bt = int((~ex.train_one_validate_other & ex.both_in_training).sum())
cv.panel("b", 67, 0, 113, 46, f"Cross-series use in {n_tv} papers")
ax = cv.rect(67, 5.5, 113, 43.0); ax.set_xlim(0, 113); ax.set_ylim(0, 40.5); ax.axis("off")
STG = [("s1", 27.0, ["Training + validation", "Training only"], "GSE57691 role"),
       ("s2", 56.0, ["Validation use", "Training only"], "GSE98278 role"),
       ("s3", 85.0, ["Replicating", "Not replicating"], "Signature replicates")]
UNIT = 1.55; NG = 2.8; BW = 2.2; YTOP = 33.6
node_y = {}
for key_, x_, cats, hdr in STG:
    y = YTOP
    for c in cats:
        n_ = int((ex[key_] == c).sum()); node_y[(key_, c)] = [y - n_ * UNIT, y]; y -= n_ * UNIT + NG
    ax.text(x_ + BW / 2, YTOP + 3.4, hdr, ha="center", va="bottom", fontsize=5.8, fontweight="bold")
def ncol(key_, c):
    if key_ == "s2" and c == "Validation use": return RED
    if key_ == "s3": return SEM["signature"] if c == "Replicating" else SEM["signature_nonrep"]
    return SEM["GSE57691"] if key_ == "s1" else SEM["null_q95"]
# flows: papers ordered consistently so ribbons stack
ex = ex.sort_values(["s1", "s2", "s3", "pmid"], ascending=[False, True, False, True]).reset_index(drop=True)
cursor_out = {k: v[1] for k, v in node_y.items()}; cursor_in = {k: v[1] for k, v in node_y.items()}
for (ka, xa_), (kb, xb_) in [(("s1", 27.0), ("s2", 56.0)), (("s2", 56.0), ("s3", 85.0))]:
    grp = ex.groupby([ka, kb], sort=False).size()
    # order bundles by target node position to limit crossings
    for (ca, cb), n_ in sorted(grp.items(), key=lambda kv: (-node_y[(ka, kv[0][0])][1], -node_y[(kb, kv[0][1])][1])):
        y0b = cursor_out[(ka, ca)]; y0a = y0b - n_ * UNIT; cursor_out[(ka, ca)] = y0a
        y1b = cursor_in[(kb, cb)]; y1a = y1b - n_ * UNIT; cursor_in[(kb, cb)] = y1a
        isdef = ((ka == "s2" and ca == "Validation use") or (kb == "s2" and cb == "Validation use"))
        b_ = band(ax, xa_ + BW, y0a, y0b, xb_, y1a, y1b, RED if isdef else SEM["null"], alpha=0.55 if isdef else 0.45, z=1)
        if isdef: red(b_, "pseudo_external_flow")
        ym = (y0a + y0b + y1a + y1b) / 4
for (key_, c), (ya, yb) in node_y.items():
    x_ = dict((k, x) for k, x, *_ in STG)[key_]
    rect_ = Rectangle((x_, ya), BW, yb - ya, fc=ncol(key_, c), ec="none", zorder=3); ax.add_patch(rect_)
    if key_ == "s2" and c == "Validation use": red(rect_, "node")
    n_ = int(round((yb - ya) / UNIT))
    lab = f"{c} ({n_})"
    if key_ == "s1": t_ = ax.text(x_ - 0.8, (ya + yb) / 2, lab.replace(" + ", " +\n"), ha="right", va="center", fontsize=5.5, linespacing=1.1)
    elif key_ == "s3": t_ = ax.text(x_ + BW + 0.8, (ya + yb) / 2, lab, ha="left", va="center", fontsize=5.5)
    else:
        lab2 = f"Validation use ({n_})" if c == "Validation use" else lab
        t_ = ax.text(x_ + BW / 2, yb + 0.5 if c == "Validation use" else ya - 0.5, lab2, ha="center", va="bottom" if c == "Validation use" else "top",
                     fontsize=5.5, color=RED if c == "Validation use" else SEM["ink"], fontweight="bold" if c == "Validation use" else "normal")
        if c == "Validation use": red(t_, "label")
ya, yb = node_y[("s2", "Validation use")]

src(ex[["pmid", "year", "t57", "v57", "t98", "v98", "train_one_validate_other", "both_in_training", "in_17_replicators", "s1", "s2", "s3",
        "provisional_abstract_only"]], P5 + "b_alluvial_19_papers")

# ===================================================================================== c: scatter + marginals
cv.panel("c", 67, 51, 55, 49, "GSE47472: sex structure inverted")
axc = cv.rect(76.5, 62.0, 34.0, 30.5); axt = cv.rect(76.5, 56.0, 34.0, 5.8); axm = cv.rect(110.8, 62.0, 6.5, 30.5)
grid = np.linspace(-0.05, 1.05, 220)
for coh, cc, tag in [("GSE57691", SEM["GSE57691"], None), ("GSE47472", RED, "GSE47472")]:
    d = sx[sx.cohort == coh]
    s_ = axc.scatter(d.XIST, d.RPS4Y1, s=7 if coh == "GSE57691" else 9, c=cc, edgecolors="white" if coh == "GSE47472" else "none",
                     linewidths=0.3, alpha=0.9, zorder=3 if tag else 2)
    kx_ = kde(d.XIST, grid, 0.25); ky_ = kde(d.RPS4Y1, grid, 0.25)
    f1 = axt.fill_between(grid, 0, kx_ / kx_.max(), color=cc, alpha=0.35, lw=0); l1, = axt.plot(grid, kx_ / kx_.max(), color=cc, lw=0.7)
    f2 = axm.fill_betweenx(grid, 0, ky_ / ky_.max(), color=cc, alpha=0.35, lw=0); l2, = axm.plot(ky_ / ky_.max(), grid, color=cc, lw=0.7)
    if tag:
        for o in (s_, f1, l1, f2, l2): red(o, tag)
axc.set_xlim(-0.02, 1.04); axc.set_ylim(-0.02, 1.04); axc.set_xticks([0, 0.5, 1]); axc.set_yticks([0, 0.5, 1])
axc.set_xlabel("XIST percentile"); axc.set_ylabel("RPS4Y1 percentile")
for a_ in (axt, axm):
    a_.axis("off")
axt.set_xlim(axc.get_xlim()); axt.set_ylim(0, 1.15); axm.set_ylim(axc.get_ylim()); axm.set_xlim(0, 1.15)
axc.text(0.03, 0.86, "GSE57691", fontsize=5.8, color=SEM["GSE57691"], va="top")
red(axc.text(0.03, 0.30, f"GSE47472\nr = {sq.loc['GSE47472', 'xist_chrY_cor']:+.2f}", fontsize=5.8, color=RED, va="top", linespacing=1.15,
             fontweight="bold"), "label")
src(sx[sx.cohort.isin(["GSE57691", "GSE47472"])], P5 + "c_sexgene_percentiles")

# ===================================================================================== d: raincloud donor overlap
cv.panel("d", 125, 51, 55, 49, "Donor overlap inconclusive")
ax = cv.rect(141.0, 57.0, 36.5, 35.5)
obs = lfj["observed_best_r"]
cats = [("null_neck_subsets_to_donors", "Neck\nsubsets"), ("null_donors_to_random_AAA", "Random\nAAA"),
        ("positive_control", "Positive\ncontrol")]
rng = np.random.default_rng(5); grid = np.linspace(0.70, 1.005, 300)
PCM = {0.05: ("o", "#3B3B3B"), 0.1: ("s", "#595959"), 0.2: ("^", "#7F7F7F"), 0.4: ("D", "#9E9E9E")}
for i, (k, lab) in enumerate(cats):
    y0 = 2 - i; v = lfd[lfd.set == k]
    if k != "positive_control":
        dd = kde(v.best_r, grid, 0.3); dd = dd / dd.max() * 0.55
        gradient_fill(ax, grid, y0 + dd, y0, SEM["null"], alpha_top=0.9, alpha_bottom=0.25)
        ax.plot(grid, y0 + dd, color=SEM["null_q95"], lw=0.4)
        ax.scatter(v.best_r, y0 - 0.22 + rng.uniform(-0.12, 0.12, len(v)), s=1.6, c=SEM["null"], edgecolors="none", alpha=0.8)
        q1, q2, q3 = np.quantile(v.best_r, [0.25, 0.5, 0.75])
        ax.add_patch(Rectangle((q1, y0 - 0.05), q3 - q1, 0.1, fc="white", ec=SEM["null_q95"], lw=0.5, zorder=4))
        ax.plot([q2, q2], [y0 - 0.05, y0 + 0.05], color=SEM["null_q95"], lw=0.8, zorder=5)
        ax.plot([v.best_r.max()] * 2, [y0 - 0.08, y0 + 0.6], color=SEM["null_q95"], lw=0.6, ls=(0, (2, 1.2)))
    else:
        for sdv, q in v.groupby("noise_sd"):
            mk, cc = PCM[round(sdv, 2)]
            ax.scatter(q.best_r, y0 + rng.uniform(-0.18, 0.18, len(q)), s=7, marker=mk, facecolors="white", edgecolors=cc, linewidths=0.6, zorder=3)
ax.axvline(obs, color=SEM["ink"], lw=0.9, zorder=6)
ax.text(obs - 0.005, 2.78, f"{obs:.3f}", fontsize=6.5, ha="right", va="center", fontweight="bold")
ax.set_yticks([2, 1, 0]); ax.set_yticklabels([c[1] for c in cats], linespacing=1.3, fontsize=5.3)
ax.set_ylim(-0.45, 3.0); ax.set_xlim(0.70, 1.005); ax.set_xticks([0.7, 0.8, 0.9, 1.0])
ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
ax.set_xlabel("Best-map fingerprint r")

src(lfd.assign(observed_best_r=obs), P5 + "d_label_free_overlap_draws")

# ===================================================================================== e: detection curves
cv2.panel("d", 90, 60, 90, 56, "Marker screen: gross only")
ax = cv2.rect(101.0, 66.5, 70.0, 39.0)
m = mis[mis.frac_rows_permuted > 0].sort_values("frac_rows_permuted")
gradient_fill(ax, m.frac_rows_permuted.values, m.detect_R2.values, 0, SEM["null_q95"], alpha_top=0.35, alpha_bottom=0.02)
for col, lab, mk, ls, cc in [("detect_R2", "R2 any marker", "o", "-", SEM["ink"]), ("detect_R3", "R3 R1 or sex r", "s", "--", SEM["axis"]),
                             ("detect_R1", "R1 median marker", "^", ":", SEM["null"])]:
    ax.plot(m.frac_rows_permuted, m[col], ls=ls, marker=mk, ms=2.6, color=cc, lw=0.9, label=lab, mfc=cc, mec="white", mew=0.3)
    yl_end = {"detect_R2": m[col].iloc[-1] + 0.02, "detect_R3": m[col].iloc[-1] - 0.07, "detect_R1": m[col].iloc[-1]}[col]
    ax.text(1.12, yl_end, lab.split()[0], fontsize=5.5, va="center", ha="left", color=cc)
ax.set_xscale("log"); ax.set_xlim(0.008, 1.0); ax.set_ylim(-0.02, 1.04); ax.spines["right"].set_visible(False)
ax.set_xticks([0.01, 0.1, 1]); ax.set_xticklabels(["0.01", "0.1", "1"])
ax.set_xlabel("Rows misaligned, f"); ax.set_ylabel("Detection rate"); ax.set_clip_on(False)
r20 = m[m.frac_rows_permuted <= 0.2][["detect_R1", "detect_R2", "detect_R3"]].max().max()
src(mis, P5 + "e_misalignment_detection")

# ===================================================================================== f: GSE183464 strip
d = sx[sx.cohort == "GSE183464"].copy()
d["disc"] = ((d.RPS4Y1 > 0.5) & (d.sex_label == "female")) | ((d.RPS4Y1 <= 0.5) & (d.sex_label == "male"))
nd = int(d.disc.sum()); assert nd == int(sq.loc["GSE183464", "n_discordant"])
nM, nF = int((d.sex_label == "male").sum()), int((d.sex_label == "female").sum())
cv.panel("f", 80, 104, 36, 54, f"GSE183464: {nd}/{len(d)} discordant")
ax = cv.rect(90.0, 111.0, 23.5, 36.5)
d["x"] = d.sex_label.map({"male": 0, "female": 1}); jit = np.random.default_rng(2).uniform(-0.17, 0.17, len(d))
ok = ~d.disc
ax.scatter(d.x[ok] + jit[ok.values], d.RPS4Y1[ok], s=13, c=SEM["ink"], edgecolors="none", zorder=3)
red(ax.scatter(d.x[d.disc] + jit[d.disc.values], d.RPS4Y1[d.disc], s=15, c=RED, edgecolors="none", zorder=4), "GSE183464")
ax.axhline(0.5, color=SEM["null_q95"], lw=0.6, ls=(0, (1, 1.2)))
ax.set_xticks([0, 1]); ax.set_xticklabels(["Male", "Female"]); ax.set_xlim(-0.55, 1.55); ax.set_ylim(-0.03, 1.05)
ax.set_xlabel("Recorded sex"); ax.set_ylabel("RPS4Y1 percentile"); ax.set_yticks([0, 0.5, 1])
src(d[["sample", "group", "sex_label", "RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "disc"]], P5 + "f_GSE183464_sex")

# ===================================================================================== g: label-swap tile matrix
rec = pd.concat([sw1[sw1.truth == "recorded_labels"][["cohort", "n", "k_swapped", "sensitivity", "false_flag_rate"]], sw2])
cv2.panel("c", 0, 60, 84, 56, "Sex check operating range")
coh_order = ["GSE7084", "GSE205071", "GSE155468_scRNA_pseudobulk", "GSE183464"]
clab = {"GSE7084": "GSE7084", "GSE205071": "GSE205071", "GSE155468_scRNA_pseudobulk": "GSE155468 (sc)", "GSE183464": "GSE183464"}
ax = cv2.rect(24.0, 71.0, 58.0, 32.0)
ks = sorted(rec.k_swapped.unique())
for j, (met, off) in enumerate([("sensitivity", 0), ("false_flag_rate", len(ks) + 0.6)]):
    for i, coh in enumerate(coh_order):
        q = rec[rec.cohort == coh].set_index("k_swapped")
        for kk_, k in enumerate(ks):
            v = float(q.loc[k, met])
            rect_ = Rectangle((off + kk_, len(coh_order) - 1 - i), 0.94, 0.94, fc=CMAP_GREY(0.06 + 0.9 * v), ec="none")
            rect_.set_gid("cmap:grey_ramp"); ax.add_patch(rect_)
            vt = "1" if v >= 0.995 else ("0" if v <= 0.005 else f"{v:.2f}"[1:])
            ax.text(off + kk_ + 0.47, len(coh_order) - 1 - i + 0.47, vt, ha="center", va="center", fontsize=5.2,
                    color="white" if v > 0.55 else SEM["ink"])
    ax.text(off + len(ks) / 2 - 0.03, len(coh_order) + 0.25, "Sensitivity" if j == 0 else "False flag", ha="center", va="bottom", fontsize=5.5)
    for kk_, k in enumerate(ks): ax.text(off + kk_ + 0.47, -0.3, str(k), ha="center", va="top", fontsize=5.2)
ax.text((2 * len(ks) + 0.6) / 2, -1.15, "Labels swapped, k", ha="center", va="top", fontsize=6)
ax.set_xlim(-0.1, 2 * len(ks) + 0.6); ax.set_ylim(-0.1, len(coh_order) + 0.1); ax.axis("off")
for i, coh in enumerate(coh_order):
    t_ = ax.text(-0.25, len(coh_order) - 1 - i + 0.47, clab[coh], ha="right", va="center", fontsize=5.5, color=RED if coh == "GSE183464" else SEM["ink"])
    if coh == "GSE183464": red(t_, "label")
src(rec, P5 + "g_sex_swap_operating_characteristics")

# ===================================================================================== g: contamination, 100% stacked bars per library
cv.panel("g", 119, 104, 61, 54, "Epithelial signal in controls")
ax = cv.rect(129.0, 111.0, 50.0, 36.5)
flag = (epi.dataset == "GSE166676") & epi.condition.str.contains("Control")
ctl = epi[flag].sort_values("frac_epi_marker2", ascending=False).reset_index(drop=True); oth = epi[~flag]
dsets = ["GSE155468", "GSE166676", "GSE224587", "GSE237230"]; xb = 0.0; gx = {}
for ds in dsets:
    q_ = epi[epi.dataset == ds].assign(fl=lambda d_: (d_.dataset == "GSE166676") & d_.condition.str.contains("Control")).sort_values("frac_epi_marker2", ascending=False)
    x0g = xb
    for rl_ in q_.itertuples():
        v = rl_.frac_epi_marker2 * 100
        b1 = ax.bar([xb], [v], width=0.8, color=RED if rl_.fl else SEM["ink"], lw=0, zorder=2)
        ax.bar([xb], [100 - v], bottom=[v], width=0.8, color=SEM["null_band"], lw=0, zorder=1)
        if rl_.fl:
            red(b1, "GSE166676")
            red(ax.text(xb, v + 2.0, f"{v:.1f}%", ha="center", va="bottom", fontsize=6.0, color=RED, fontweight="bold", rotation=90), "label")
        xb += 1
    gx[ds] = (x0g + xb - 1) / 2; xb += 1.2
ax.set_xticks([gx[d_] for d_ in dsets]); ax.set_xticklabels([d_.replace("GSE", "") for d_ in dsets], fontsize=5.5); ax.tick_params(axis="x", length=0)
ax.set_xlim(-0.8, xb - 0.6); ax.set_ylim(0, 100); ax.set_yticks([0, 50, 100])
ax.set_ylabel("Epithelial-like cells (%)"); ax.set_xlabel("Library, by dataset (GSE)")
src(epi.assign(flagged_control=flag), P5 + "g_epithelial_fraction_by_library")

# ===================================================================================== i: GSE205071 constant column
cv2.panel("a", 0, 0, 84, 56, "GSE205071: constant column")
ax = cv2.rect(9.0, 6.5, 74.0, 40.0)
q = g205.reset_index(drop=True); xs = np.arange(len(q)); bad = q.sd.values == 0
for x_, r__ in zip(xs[~bad], q[~bad].itertuples()):
    ax.plot([x_, x_], [r__.q05, r__.q95], color=SEM["null"], lw=1.6, solid_capstyle="round", zorder=1)
    ax.plot([x_ - 0.3, x_ + 0.3], [r__.q50] * 2, color=SEM["ink"], lw=0.8, zorder=2)
bs = q[bad].iloc[0]
red(ax.scatter(xs[bad], q.q50[bad], s=16, c=RED, marker="D", edgecolors="none", zorder=4), "GSE205071")
red(ax.text(xs[bad][0], bs.q50 - 0.7, bs["sample"], fontsize=5.5, color=RED, ha="center", va="top", fontweight="bold"), "label")
typo = q.patient.astype(str).str.contains("14_010b")
if typo.any():
    xt_ = xs[typo.values][0]
    red(ax.scatter([xt_], [q.q95[typo].iloc[0] + 0.55], s=9, marker="v", facecolors="white", edgecolors=RED, linewidths=0.7), "typo")
ax.set_xlim(-1, len(q)); ax.set_ylim(3.0, 13.0); ax.set_xticks([0, 11, 23]); ax.set_xticklabels(["1", "12", "24"])
ax.set_xlabel("Sample"); ax.set_ylabel("log2 expression")
src(q, P5 + "i_GSE205071_per_sample")

# ===================================================================================== i: symbol-split bubble dot matrix
n_split_genes = int(hmap.merged_into_existing.sum()); n_absent = len(gabs)
cv2.panel("b", 90, 0, 90, 56, f"{n_split_genes} genes split by symbol")
ax = cv2.rect(108.0, 7.0, 68.0, 26.0)
dsj = ["GSE155468", "GSE166676", "GSE224587", "GSE237230"]
pairs = list(dict.fromkeys(zip(ssp.old, ssp.new)))
xx = 0; xt, xl = [], []
for (o_, n_) in pairs:
    for (sym, colname) in [(o_, "det_old"), (n_, "det_new")]:
        for i, ds in enumerate(dsj):
            r__ = ssp[(ssp.dataset == ds) & (ssp.old == o_)].iloc[0]; v = r__[colname]; y = len(dsj) - 1 - i
            if v > 0:
                pt = ax.scatter(xx, y, s=6 + 46 * v, c=[CMAP_SIG(0.3 + 0.7 * v)], edgecolors="none", zorder=3); pt.set_gid("cmap:sig_ramp")
            else:
                ax.scatter(xx, y, s=3, facecolors="none", edgecolors=SEM["null"], linewidths=0.4, zorder=2)
        xt.append(xx); xl.append(sym); xx += 1
    red(ax.plot([xx - 2 - 0.25, xx - 1 + 0.25], [len(dsj) - 0.35] * 2, color=RED, lw=0.9, solid_capstyle="butt")[0], "split_bracket")
    xx += 0.55
ax.set_xticks(xt); ax.set_xticklabels(xl, rotation=90, fontsize=5.2); italic_ticks(ax, "x")
ax.set_yticks(range(len(dsj))); ax.set_yticklabels(dsj[::-1], fontsize=5.2)
ax.set_xlim(-0.6, xx - 0.95); ax.set_ylim(-0.6, len(dsj) - 0.2)
for sp in ["left", "bottom"]: ax.spines[sp].set_visible(False)
ax.tick_params(length=0, pad=1)
kax = cv2.rect(108.0, 50.5, 50.0, 5.0); kax.axis("off"); kax.set_xlim(0, 37); kax.set_ylim(0, 5)
for k_, v in enumerate([0.1, 0.5, 1.0]):
    pt = kax.scatter([3.0 + k_ * 7.5], [2.5], s=6 + 46 * v, c=[CMAP_SIG(0.3 + 0.7 * v)], edgecolors="none"); pt.set_gid("cmap:sig_ramp")
    kax.text(4.8 + k_ * 7.5, 2.5, f"{v:g}", fontsize=5.2, va="center")
kax.scatter([25.0], [2.5], s=3, facecolors="none", edgecolors=SEM["null"], linewidths=0.4); kax.text(26.2, 2.5, "absent", fontsize=5.2, va="center")
src(ssp.assign(n_genes_split_total=n_split_genes, n_genes_absent_in_some_reference=n_absent), P5 + "i_symbol_split")

# ===================================================================================== k: chord of train/validation splits
cv.panel("e", 0, 104, 76, 54, "Train/validation splits across corpus")
ax = cv.rect(0, 109.5, 77, 48.5); ax.set_xlim(-39.5, 38.5); ax.set_ylim(-24.25, 24.25)
# sub-counts of the GSE57691/GSE47472 split papers (cited in the text with Fig. 5e)
def _split57_47(r):
    return ("GSE57691" in r.tr and "GSE47472" in r.va) or ("GSE47472" in r.tr and "GSE57691" in r.va)
SPL = [r for r in el.itertuples() if _split57_47(r)]
n_split_valnotrain = sum(1 for r in SPL if (("GSE57691" in r.tr and "GSE47472" in r.va and "GSE47472" not in r.tr) or
                                            ("GSE47472" in r.tr and "GSE57691" in r.va and "GSE57691" not in r.tr)))
n_split_onerole = sum(1 for r in SPL if (("GSE57691" in r.tr) != ("GSE57691" in r.va)) and (("GSE47472" in r.tr) != ("GSE47472" in r.va))); ax.set_aspect("equal"); ax.axis("off")
use = Counter(g for a in el["all"] for g in a)
MAIN = [g for g, n in use.most_common() if n >= 5] + ["GSE205071"]
def node(g): return g if g in MAIN else "Other"
pairs_c = Counter()
for r__ in el.itertuples():
    seen = set()
    for a in r__.tr:
        for b in r__.va:
            if a == b: continue
            na, nb = node(a), node(b)
            if na == nb: continue
            seen.add(tuple(sorted((na, nb))))
    for pr in seen: pairs_c[pr] += 1
NODES = MAIN + ["Other"]
n_other_series = len([g for g in use if g not in MAIN])
assert pairs_c[("GSE57691", "GSE98278")] == n_tv and pairs_c[("GSE47472", "GSE57691")] == n_split
tot = {nn: sum(v for pr, v in pairs_c.items() if nn in pr) for nn in NODES}
GAPK = 3.0; span = 360 - GAPK * len(NODES); unit = span / sum(tot.values())
RCH, RB0 = 13.0, 14.0
DEF = {"GSE47472", "GSE98278", "GSE183464", "GSE166676", "GSE205071"}
def ncol_k(g):
    if g in DEF: return RED
    return {"GSE57691": SEM["GSE57691"], "GSE232911": SEM["GSE232911"]}.get(g, SEM["null"])
start = {}; t = 0.0
for nn in NODES:
    start[nn] = t; t += tot[nn] * unit + GAPK
cur = dict(start)
segs = {}
# order each node's ribbons by partner position to reduce crossings
for nn in NODES:
    partners_ = sorted([pr for pr in pairs_c if nn in pr], key=lambda pr: (NODES.index(pr[0] if pr[1] == nn else pr[1]) - NODES.index(nn)) % len(NODES), reverse=True)
    for pr in partners_:
        w = pairs_c[pr] * unit; segs[(nn, pr)] = (cur[nn], cur[nn] + w); cur[nn] += w
for pr, v in sorted(pairs_c.items(), key=lambda kv: kv[1]):
    a0, a1 = segs[(pr[0], pr)]; b0, b1 = segs[(pr[1], pr)]
    if pr == ("GSE57691", "GSE98278"): cc, al, gid = RED, 0.8, "defect_pseudo_external"
    elif pr == ("GSE47472", "GSE57691"): cc, al, gid = SEM["null_q95"], 0.75, None
    elif "GSE57691" in pr: cc, al, gid = SEM["GSE57691"], 0.30, None
    else: cc, al, gid = SEM["null"], 0.35, None
    ribbon(ax, a0, a1, b0, b1, RCH, cc, alpha=al, gid=gid, z=3 if gid or pr == ("GSE47472", "GSE57691") else 2)
umax = max(use[g] for g in MAIN)
BARS = 5.0
LAB_K = []
for nn in NODES:
    t0, t1 = start[nn], start[nn] + tot[nn] * unit
    w_ = annulus(ax, t0, t1, RCH, RCH + 0.9, fc=ncol_k(nn), ec="none")
    if nn in DEF: red(w_, "series")
    nu = use[nn] if nn != "Other" else int(sum(1 for r__ in el.itertuples() if any(g not in MAIN for g in r__.all)))
    hb = nu / umax * BARS
    tm = (t0 + t1) / 2; tw = min(t1 - t0, 9.0)
    b_ = annulus(ax, tm - tw / 2, tm + tw / 2, RCH + 1.4, RCH + 1.4 + hb, fc=ncol_k(nn) if nn != "Other" else SEM["null_band"], ec="none")
    if nn in DEF: red(b_, "bar")
    LAB_K.append(dict(nn=nn, tm=tm, r_end=RCH + 1.4 + hb, nu=nu))
LK = pd.DataFrame(LAB_K); RLK = RCH + 1.4 + BARS + 1.2
LK["x0"], LK["y0"] = xy(LK.tm, RLK); LK["side"] = np.where((LK.tm % 360) < 180, 1, -1); LK["yl"] = LK.y0
for sd in (1, -1):
    ix = LK.index[LK.side == sd]; ys_ = LK.loc[ix, "y0"].sort_values(); yv = ys_.values.copy()
    for _ in range(3000):
        mv = False
        for k_ in range(1, len(yv)):
            if yv[k_] - yv[k_ - 1] < 3.2: d_ = (3.2 - (yv[k_] - yv[k_ - 1])) / 2; yv[k_ - 1] -= d_; yv[k_] += d_; mv = True
        if not mv: break
    LK.loc[ys_.index, "yl"] = yv
for rr in LK.itertuples():
    nn = rr.nn
    xe, ye = xy(rr.tm, rr.r_end + 0.3)
    xl = rr.side * np.sqrt(max(RLK ** 2 - rr.yl ** 2, 0)) + rr.side * 0.6
    ax.plot([xe, xl], [ye, rr.yl], color=SEM["null"], lw=0.35, zorder=1)
    lab = (nn if nn != "Other" else f"Other ({n_other_series} series)") + f"  {rr.nu}"
    t_ = ax.text(xl + rr.side * 0.5, rr.yl, lab, ha="left" if rr.side > 0 else "right", va="center", fontsize=5.3, color=RED if nn in DEF else SEM["ink"],
                 fontweight="bold" if nn in DEF or nn == "GSE57691" else "normal")
    if nn in DEF: red(t_, "label")
# reference ring for bar scale
# ribbon labels
for pr, txt, cc, tag in [(("GSE57691", "GSE98278"), f"{n_tv}", RED, "defect_label"), (("GSE47472", "GSE57691"), f"{n_split}", SEM["null_q95"], None)]:
    a0, a1 = segs[(pr[0], pr)]; b0, b1 = segs[(pr[1], pr)]
    xa, ya = xy((a0 + a1) / 2, RCH); xb, yb = xy((b0 + b1) / 2, RCH)
    t_ = ax.text(0.5 * (xa + xb) * 0.5, 0.5 * (ya + yb) * 0.5, txt, fontsize=6, fontweight="bold", color="white", ha="center", va="center",
                 bbox=dict(boxstyle="round,pad=0.15", fc=cc, ec="none"), zorder=6)
    if tag: t_.set_gid(tag); t_.get_bbox_patch().set_gid(tag)
kxk = -36.5

K = pd.DataFrame([
    ("GSE98278 re-deposit of GSE57691", n_tv, "papers training on GSE57691 and validating on GSE98278 (or reverse)", True),
    ("GSE47472 misalignment", n_use["GSE47472"], "papers using GSE47472", True),
    ("GSE47472/57691 donors (inconclusive)", n_split, "papers splitting the two series", False),
    ("GSE183464 sex labels", n_use["GSE183464"], "papers using GSE183464", True),
    ("GSE166676 contamination", n_use["GSE166676"], "papers using GSE166676", True),
    ("GSE205071 constant column", n_use["GSE205071"], "papers using GSE205071", True)],
    columns=["defect", "n_papers", "exposure_definition", "confirmed_defect"])
src(K, P5 + "k_corpus_exposure_by_defect")
src(pd.DataFrame([dict(series_a=a, series_b=b, n_papers_split=v) for (a, b), v in pairs_c.items()]), P5 + "k_chord_links")
src(pd.DataFrame([dict(series=nn, papers_using=(use[nn] if nn != "Other" else None), chord_total=tot[nn]) for nn in NODES]), P5 + "k_chord_nodes")
for g_ in ["GSE47472", "GSE183464", "GSE166676", "GSE205071"]: assert use[g_] == n_use[g_]

# ===================================================================================== numbers / legend / audit
num = dict(eAAA_n=len(e_), eAAA_unique=int(e_.partner.nunique()), eAAA_rmin=e_.best.min(), eAAA_rmax=e_.best.max(), eAAA_gapmin=e_.gap.min(),
           eAAA_gapmax=e_.gap.max(), rAAA_n=len(r_), rAAA_gapmax=bp[bp.group == "rAAA"].gap.max(), within57691_max=wmax["GSE57691"],
           within98278_max=wmax["GSE98278"], n_use57691=n_use["GSE57691"], n_use98278=n_use["GSE98278"], n_both=n_both, n_train_validate=n_tv,
           n_both_training_only=n_bt, n_split_57691_47472=n_split, label_free_obs=obs, null_neck_max=lfj["null_neck_to_donors_r_max"],
           null_aaa_max=lfj["null_donors_to_randomAAA_r_max"], p_null=lfj["p_obs_vs_null_neck"], GSE183464_disc=nd,
           epi_ctrl1=float(ctl.frac_epi_marker2.iloc[0]), epi_ctrl2=float(ctl.frac_epi_marker2.iloc[1]), epi_other_max=float(oth.frac_epi_marker2.max()),
           n_split_genes=n_split_genes, n_absent=n_absent, n_use47472=n_use["GSE47472"], n_use166676=n_use["GSE166676"], n_use183464=n_use["GSE183464"],
           n_use205071=n_use["GSE205071"], marker_median_47472=mq.loc["GSE47472", "marker_median"], xist_chrY_47472=sq.loc["GSE47472", "xist_chrY_cor"],
           pc_median_sd02=float(lfd[(lfd.set == "positive_control") & (lfd.noise_sd == 0.2)].best_r.median()),
           pc_median_sd04=float(lfd[(lfd.set == "positive_control") & (lfd.noise_sd == 0.4)].best_r.median()),
           max_detect_f_le_02=float(r20), n_libraries=len(epi), const_value=float(bs.q50), n_rAAA_partners=int(bp[bp.group == "rAAA"].partner.nunique()), n_split_valnotrain=n_split_valnotrain, n_split_onerole=n_split_onerole)
expect = dict(eAAA_rmin=0.957, eAAA_rmax=0.983, eAAA_gapmin=0.041, eAAA_gapmax=0.158, rAAA_gapmax=0.012, within57691_max=0.969, within98278_max=0.946,
              n_use57691=74, n_use98278=27, n_both=19, n_train_validate=10, n_both_training_only=9, n_split_57691_47472=21, label_free_obs=0.937,
              null_neck_max=0.917, null_aaa_max=0.857, GSE183464_disc=6, n_split_genes=865, n_use47472=52, marker_median_47472=0.44, xist_chrY_47472=0.71,
              pc_median_sd02=0.991, pc_median_sd04=0.943, epi_ctrl1=0.731, epi_ctrl2=0.156, epi_other_max=0.017, n_absent=1412, const_value=6.248,
              max_detect_f_le_02=0.35, n_split_valnotrain=12, n_split_onerole=11)
mism = []
if not (aaa_only["n_unique"] == num["eAAA_unique"] and abs(aaa_only["rmin"] - num["eAAA_rmin"]) < 1e-12 and abs(aaa_only["gapmax"] - num["eAAA_gapmax"]) < 1e-12):
    mism.append("Fig5a: eAAA statistics differ between all-array and AAA-only partner search")
resolved = [] ; resolved.append(f"RESOLVED in manuscript publication — Fig5a description: publication legend/manuscript said 'against the 49 GSE57691 AAA arrays', but the stored best-partner table "
            f"(analysis15_GSE98278_best_GSE57691_partner.csv) searched all {len(order57)} GSE57691 arrays ({n57['AAA']} AAA, {n57['AOD']} AOD, {n57['Control']} control); "
            f"2 rAAA best partners are AOD arrays. eAAA results are identical with an AAA-only search (31 unique partners, r {aaa_only['rmin']:.3f}-{aaa_only['rmax']:.3f}, "
            f"gap {aaa_only['gapmin']:.3f}-{aaa_only['gapmax']:.3f}); rAAA gap max {aaa_only['rAAA_gapmax']:.3f} (AAA-only) vs {num['rAAA_gapmax']:.3f}. publication legend corrected.")
for k, v in expect.items():
    dec = len(repr(v).split(".")[1]) if "." in repr(v) else 0
    if round(num[k], dec) != round(v, dec): mism.append(f"Fig5 {k}: data {num[k]} vs manuscript/summary {v}")
json.dump({"numbers": num, "values_checked": expect, "mismatches": mism, "resolved_mismatches": resolved}, open(OUTD + STEM + ".numbers.json", "w"), indent=1, default=float)
src(pd.DataFrame([num]).T.reset_index().rename(columns={"index": "quantity", 0: "value"}), P5 + "numbers")

legend = f"""# Figure 5. The data-integrity module flags defects in widely reused AAA resources.

**(a)** Each of the {len(bp)} GSE98278 arrays (left nodes; red, {len(e_)} elective AAA, eAAA; open, {len(r_)} ruptured AAA, rAAA) linked to its best partner among all {len(order57)} GSE57691 arrays (right nodes; circles, {n57['AAA']} AAA; squares, {n57['AOD']} aortic occlusive disease; triangles, {n57['Control']} controls; filled, partner of an eAAA array) on within-sample rank-normalised profiles of shared harmonised genes. Left tracks: best-partner Pearson r (dashed line, highest within-cohort r in GSE57691, {wmax['GSE57691']:.3f}; GSE98278 within-cohort maximum {wmax['GSE98278']:.3f}; dotted line, the fixed r > 0.99 duplicate rule, which misses every pair) and gap to the second-best partner. All {len(e_)} eAAA arrays have a unique best partner ({e_.partner.nunique()} distinct partners, red bands; r {e_.best.min():.3f}–{e_.best.max():.3f}; gap {e_.gap.min():.3f}–{e_.gap.max():.3f}), whereas the {len(r_)} rAAA arrays have none (gap ≤ {num['rAAA_gapmax']:.3f}; grey bands). Restricting partners to the {n57['AAA']} AAA arrays leaves every eAAA statistic unchanged.
**(b)** Sankey diagram of the {n_both} corpus papers that use both series (band width ∝ papers): role of GSE57691, role of GSE98278, and whether the paper's signature is among the 17 replicating signatures (blue). Red, the {n_tv} papers that list GSE57691 for training and GSE98278 for validation (two also train on GSE98278); {n_bt} further papers use both in training. Of {len(el)} eligible papers, {n_use['GSE57691']} use GSE57691 and {n_use['GSE98278']} use GSE98278. PMIDs are listed in the source data.
**(c)** XIST vs RPS4Y1 within-sample percentiles in GSE57691 (blue, n = {int((sx.cohort=='GSE57691').sum())} arrays; XIST–chrY r = {sq.loc['GSE57691','xist_chrY_cor']:+.2f}) and GSE47472 (red, n = {int((sx.cohort=='GSE47472').sum())}; same Illumina platform), with marginal densities. In GSE47472 both sex genes sit near background, the XIST–chrY correlation is inverted (r = {sq.loc['GSE47472','xist_chrY_cor']:+.2f}) and the median SMC-marker percentile is {mq.loc['GSE47472','marker_median']:.2f} (≥ {mq.drop('GSE47472').marker_median.min():.2f} in nine other cohorts), consistent with the probe–value misalignment reported by Hu (2026).
**(d)** Label-free donor-overlap test (raincloud: half-density, box with median and IQR, individual draws). The pairwise-correlation fingerprint of the 8 GSE47472 donor arrays was mapped exhaustively onto the 10 GSE57691 donor arrays (vertical line and number, best-map r = {obs:.3f}). Nulls: 8-subsets of GSE47472 AAA-neck arrays mapped onto GSE57691 donors (maximum {lfj['null_neck_to_donors_r_max']:.3f}) and GSE47472 donors mapped onto random 10-subsets of GSE57691 AAA arrays (maximum {lfj['null_donors_to_randomAAA_r_max']:.3f}); 100 draws each; dashed tick, null maximum; P = {lfj['p_obs_vs_null_neck']:.4f} for each (floor for 100 draws). Positive controls (identical arrays plus Gaussian noise, SD 0.05, 0.1, 0.2, 0.4: circle, square, triangle, diamond; 5 replicates each) reach median r ≥ {num['pc_median_sd02']:.3f} at SD ≤ 0.2 and {num['pc_median_sd04']:.3f} at SD 0.4. The observed value suggests donor overlap but is below identical-array controls; the test is inconclusive.
**(e)** Chord diagram of corpus exposure. Arcs, GEO series used by ≥ 5 eligible papers plus GSE205071 and all other series pooled; ribbon width ∝ papers that place the two series on opposite sides of a training/validation split; outer bars (height ∝ papers, maximum {umax}) and numbers, papers using each series. Red, flagged resources and the {n_tv} GSE57691/GSE98278 cross-series validation uses; dark grey, the {n_split} papers splitting GSE57691 and GSE47472, i.e. one series among training and the other among validation datasets (donor overlap inconclusive; of these, {n_split_valnotrain} did not also train on the validation series and {n_split_onerole} used each series in only one role). Exposure per flagged resource: GSE98278 re-deposit {n_tv}; GSE47472 misalignment {n_use['GSE47472']}; GSE183464 sex labels {n_use['GSE183464']}; GSE166676 contamination {n_use['GSE166676']}; GSE205071 constant column {n_use['GSE205071']} (definitions in Supplementary Table S10 and the source data).
**(f)** GSE183464: RPS4Y1 percentile by recorded sex ({nM} male, {nF} female; XIST is absent from the deposited table). Red, the {nd}/{len(d)} samples whose chrY expression contradicts the label; dotted line, percentile 0.5.
**(g)** Fraction of cells with ≥ 2 of EPCAM, KRT8, KRT19 and TFF3 detected, per scRNA-seq library ({len(epi)} libraries in 4 datasets; 100% stacked bars, dark segment epithelial-like). The two GSE166676 "non-aneurysmal control" libraries (red) are {num['epi_ctrl1']*100:.1f}% and {num['epi_ctrl2']*100:.1f}% epithelial-like ({ctl.n_cells.iloc[0]:,} and {ctl.n_cells.iloc[1]:,} cells); all other libraries ≤ {num['epi_other_max']*100:.1f}%.
**(h)** GSE205071: per-sample 5th–95th percentile (bar) and median (tick) of log2 expression across 21,071 genes for the 24 samples (GSM6204801–24). GSM6204818 (patient 15_007, high wall stress; red diamond) is a constant column (all values {bs.q50:.3f}). Open triangle, GSM6204811, whose GEO title typo ("14_010baortic wall") broke the patient pairing.
**(i)** Detection (fraction of cells; dot size and colour) of the old and current HGNC symbols of five example genes in four scRNA-seq datasets; open circle, symbol absent; red brackets join the two symbols of one gene. A symbol-keyed merge splits {n_split_genes} genes into dataset-exclusive, zero-filled columns, independently confirming the problem addressed by geneSync; {n_absent:,} further genes are absent from at least one dataset's feature set.
**(j)** Label-swap simulation in cohorts with recorded sex (k labels swapped, 1,000 replicates): sensitivity (left block) and false-flag rate (right block), values printed in each tile. GSE183464 (red) has low sensitivity and a high false-flag rate because its recorded labels are already discordant.
**(k)** Detection rate of the marker-sanity screen under simulated misalignment in GSE57691 (values of a fraction f of rows permuted; 500 replicates per f). R1, median SMC-marker percentile < 0.6 (dotted); R2, any marker < 0.6 (solid); R3, R1 or XIST–chrY r > −0.2 (dashed). At f ≤ 0.2 the best rule detects at most {r20*100:.0f}% of misalignments. In real cohorts, R1 and R2 flag only GSE47472.
"""
legend = legend.replace("= -", "= \u2212").replace("(-", "(\u2212")
notes = ["Primary panel a (largest panel); radial panels: e (chord) only; one Sankey (b); publication checklist (5l) dropped.",
         "publication: no banners. Red #DC0000 only on gid 'defect*' artists (defect samples, cross-series flows/ribbons, defect labels, split brackets).",
         "a: three aligned tracks (r, gap, bipartite) share the row axis; tracks are deliberately unequal widths (exemption: a_tracks).",
         "k: undirected chord, ribbon width = unique papers splitting two series across training/validation; reproduces n_tv and n_split exactly (asserted).",
         "Donuts in h are parts of a whole (epithelial-like vs other cells per library)."]
for _e in ("pdf","png"): cv2.fig.savefig(OUTD+"figS6_integrity_support."+_e, **({"dpi":600} if _e=="png" else {}))
audit = finalize(cv, STEM, row_groups=[["a", "b"], ["c", "d"], ["e", "f", "g"], ["h", "i", "j", "k"]], col_groups=[["a", "e", "h"], ["b", "c"]],
                 legend_md=legend, notes=notes, extra={"number_mismatches": mism, "resolved_mismatches": resolved},
                 exemptions=[{"group": "a_tracks", "reason": "row-aligned tracks of different widths within one panel (not comparable small multiples)"}])
tar_sources(STEM, P5)
report(audit); print("mism", mism)
print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in num.items()})
