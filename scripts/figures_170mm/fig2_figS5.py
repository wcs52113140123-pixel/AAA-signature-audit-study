"""Fig. 2 (publication; tight 3-row grid, compact circular panel h) — The replication call is calibrated; published signatures replicate above chance in a minority.
Mosaic (180 x 216 mm):
  a  false-positive rate vs n per group (Wilson CI) + fraction of simulated cohorts informative
  b  power heatmap: effect δ x signature size k x n per group (composition shift 1, 1:1)
  c  composition-only gene sets: polar heatmap of pass rate, shift (rings) x n per group (sectors)
  d  matched vs unmatched nulls: slope chart of replicating counts per scoring method
  e  ridgelines: null-corpus distributions of the replicating count for 7 rules/strata, observed marked
  f  nested donut: the 17 replicators by evaluability stratum, split into chance expectation vs excess
  g  reported vs held-out AUC with marginal densities
  h  hero circos: all 102 signatures — spokes = upper-tail percentile vs matched null per informative cohort
     (-log10 scale, ring at q95), outer track = Fisher BH q (B = 20,000), inner ring = scoring x null variants
  i  UpSet of the 35 signatures replicating under >= 1 of 6 scoring x null variants (12 under all six)
All numbers are read from processed/audit tables.
"""
import sys, json
import numpy as np, pandas as pd
sys.path.insert(0, "fig_publication")
from plot_common import *
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Rectangle, Circle
from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm, ListedColormap
from scipy.stats import wilcoxon, gaussian_kde

setup()
A1 = f"{ROOT}/processed/audit"; A2 = f"{A1}/phase2"; P3 = f"{ROOT}/processed/figure_inputs/source_data/prep"
STEM = "fig2_calibration_publication"
INK, AX = SEM["ink"], SEM["axis"]
SIGC = SEM["signature"]; DARK = "#003C67"

# ------------------------------------------------------------------ data
sim = pd.read_csv(f"{A2}/analysis14_simulation_summary.csv")
NREPS_TOTAL = int(sim.reps.sum())
nr = sim[sim.scenario == "null_random"]
agg = nr.assign(e=nr.rate_exceed * nr.reps, i=nr.frac_informative * nr.reps).groupby("n_ctrl")[["e", "i", "reps"]].sum()
fpr_n = pd.DataFrame({"n_per_group": agg.index, "reps": agg.reps.values, "n_exceed": agg.e.round().astype(int).values,
                      "fpr": (agg.e / agg.reps).values, "frac_informative": (agg.i / agg.reps).values})
_, fpr_n["fpr_lo"], fpr_n["fpr_hi"] = wilson(fpr_n.n_exceed, fpr_n.reps)
fpr_all = (nr.rate_exceed * nr.reps).sum() / nr.reps.sum(); n_null = int(nr.reps.sum())
write_src(fpr_n, "fig2a_fpr_by_n")
pw = sim[(sim.ratio == 1) & (sim["shift"] == 1) & sim.scenario.str.startswith("signal")].copy()
pw["effect_sd"] = pw.scenario.str.replace("signal_", "").astype(float)
pw = pw[["effect_sd", "k", "n_ctrl", "reps", "rate_exceed", "rate_exceed_lo", "rate_exceed_hi"]].sort_values(["effect_sd", "k", "n_ctrl"])
write_src(pw, "fig2b_power_by_effect_k_n_shift1_ratio1")
nc = sim[sim.scenario == "null_composition"]
cagg = nc.assign(e=nc.rate_exceed * nc.reps).groupby(["shift", "n_ctrl"])[["e", "reps"]].sum().reset_index()
cagg["n_exceed"] = cagg.e.round().astype(int); cagg["rate"] = cagg.e / cagg.reps
_, cagg["lo"], cagg["hi"] = wilson(cagg.n_exceed, cagg.reps)
cagg = cagg.drop(columns="e"); write_src(cagg, "fig2c_composition_only_exceedance")
alt = pd.read_csv(f"{A2}/analysis14_alt_scoring_null_concordance.csv")
write_src(alt, "fig2d_matched_vs_unmatched_counts")
analysis01 = pd.read_csv(f"{A2}/analysis01_replication_vs_null_corpora.csv")
analysis01b = pd.read_csv(f"{A2}/analysis01_replication_vs_null_corpora_B20000.csv")
KA = analysis01[analysis01.null_variant == "A"].set_index("criterion")
nullA = pd.read_csv(f"{P3}/analysis01_null_corpora_counts_B1000_A.csv")
nullA20 = pd.read_csv(f"{P3}/analysis01_null_corpora_counts_B20000_A.csv")
rows_e = [("All, lenient", "lenient", analysis01, nullA), ("All, strict", "strict", analysis01, nullA),
          ("Dual-cohort, lenient", "lenient_dual", analysis01, nullA), ("Single-cohort, lenient", "lenient_single", analysis01, nullA),
          ("Dual-cohort, strict", "strict_dual", analysis01, nullA), ("No abstract-only, lenient", "lenient_excl_abstract", analysis01, nullA),
          ("All, lenient, B = 20,000", "lenient", analysis01b, nullA20)]
E, Edraws = [], []
for lab, crit, tab, draws in rows_e:
    r = tab[(tab.null_variant == "A") & (tab.criterion == crit)].iloc[0]
    assert abs(draws[crit].mean() - r.null_mean) < 1e-9, (lab, draws[crit].mean(), r.null_mean)
    E.append({"row": lab, "criterion": crit, "B": "20000" if tab is analysis01b else "1000", "observed": int(r.observed),
              "denominator": int(r.denominator), "null_mean": r.null_mean, "null_q025": r.null_q025, "null_q975": r.null_q975,
              "p_ge_obs": r.p_ge_obs, "excess": r.excess, "excess_lo": r.excess_lo, "excess_hi": r.excess_hi})
    Edraws.append(pd.DataFrame({"row": lab, "draw": np.arange(1, len(draws) + 1), "count": draws[crit].values}))
E = pd.DataFrame(E); write_src(E, "fig2e_f_strata_observed_vs_null")
write_src(pd.concat(Edraws), "fig2e_null_corpus_counts_by_rule_variantA")
rv = pd.read_csv(f"{A1}/audit_reported_vs_external_auc.csv")
wx = wilcoxon(rv.rep_auc_med, rv.obs_ext_auc)
write_src(rv, "fig2g_reported_vs_external_auc")
fq = pd.read_csv(f"{A2}/analysis01_per_signature_combined_p_B20000.csv").set_index("sig_id")
n_q10 = int((fq.q_fisher < 0.10).sum()); n_q05 = int((fq.q_fisher < 0.05).sum())
vs = pd.read_csv(f"{A2}/analysis14_alt_scoring_null_replicating_sets.csv").set_index("sig_id")
ps = pd.read_csv(f"{A1}/per_signature_primary_summary.csv").set_index("sig_id")
vcols = ["rank_matched", "ssgsea_matched", "meanz_matched", "rank_unmatched", "ssgsea_unmatched", "meanz_unmatched"]
M = vs[vcols].astype(bool)
M = M[M.any(axis=1)].copy()
M["engine"] = ps.loc[M.index, "replicates"].astype(bool)
M["n_variants"] = M[vcols].sum(1)
n_robust = int((M.n_variants == 6).sum()); n_any = len(M)
robust_in_engine = bool(M[M.n_variants == 6].engine.all())
M["combo"] = M[vcols].astype(int).astype(str).agg("".join, axis=1)
write_src(M.reset_index(), "fig2i_variant_membership")
UP = M.groupby("combo").agg(n=("engine", "size"), n_primary=("engine", "sum"), n_var=("n_variants", "first")).reset_index()
UP = UP.sort_values(["n", "n_var"], ascending=[False, False]).reset_index(drop=True)
write_src(UP, "fig2i_upset_intersections")
setsize = {v: int(vs[v].astype(bool).sum()) for v in vcols}
for v in vcols:
    s_, n_ = v.split("_")
    assert setsize[v] == int(alt[(alt.scoring == s_) & (alt["null"] == n_)].n_replicating.iloc[0]), v
n_eval = len(ps); n_rep = int(ps.replicates.sum())

# hero table: per signature x informative external cohort
loco = pd.read_csv(f"{A1}/audit_primary_loco.csv")
INFC = ["GSE57691", "GSE232911"]
inf = loco[loco.heldout.isin(INFC) & loco.external].copy()
assert set(inf.sig_id) == set(ps.index) and len(inf) == int(ps.n_inf_ext.sum())
assert ((inf.auc > inf.null_q95) == (inf.pct_vs_null > 0.95)).all()
inf["upper_tail"] = np.maximum(1 - inf.pct_vs_null, 0.001)
HT = ps[["n_inf_ext", "replicates", "provisional_abstract_only", "mean_pct"]].copy()
for c in INFC:
    HT[f"pct_{c}"] = inf[inf.heldout == c].set_index("sig_id").pct_vs_null.reindex(HT.index)
    HT[f"auc_{c}"] = inf[inf.heldout == c].set_index("sig_id").auc.reindex(HT.index)
HT["q_fisher_B20000"] = fq.q_fisher.reindex(HT.index)
HT["n_variants"] = M.n_variants.reindex(HT.index).fillna(0).astype(int)
HT["stratum"] = np.where(HT.n_inf_ext == 2, "dual", "single")
HT = HT.reset_index()
HT = HT.sort_values(["stratum", "replicates", "mean_pct"], ascending=[True, False, False]).reset_index(drop=True)
write_src(HT, "fig2h_per_signature_circos")
assert int(HT.replicates.sum()) == n_rep

# ------------------------------------------------------------------ figure
H = 175
G = Grid(height_mm=H)
fig = G.fig
T1, T2, T3 = 1.0, 52.0, 111.0

# ---- a: FPR line + Wilson ribbon; informative fraction as a thin area track
G.slot("a", 2.0, T1, 48.0, 47.0, title="Calibrated at nominal 5%")
axa_top = G.ax("a", 12.0, T1 + 5.5, 37.0, 5.5); axa_top.set_label("a_top")
axa = G.ax("a", 12.0, T1 + 13.5, 37.0, 25.0)
nn = fpr_n.n_per_group.values
xx = np.arange(len(nn))
axa_top.fill_between(xx, 0, fpr_n.frac_informative, color="#D5D5D5", lw=0)
axa_top.plot(xx, fpr_n.frac_informative, color=AX, lw=0.8)
axa_top.set_xlim(-0.4, len(nn) - 0.6); axa_top.set_ylim(0, 1.0); axa_top.set_yticks([0, 1]); axa_top.set_xticks([])
axa_top.spines["bottom"].set_visible(False); axa_top.tick_params(axis="y", labelsize=5)
axa_top.text(len(nn) - 1.05, 0.45, "informative", fontsize=5, color=INK, ha="right", va="center")
axa.axhline(0.05, color=SEM["q95"], lw=0.6, ls=(0, (3, 1.5)))
axa.fill_between(xx, fpr_n.fpr_lo, fpr_n.fpr_hi, color=tint(SEM["null"], 0.45), lw=0, zorder=1)
axa.plot(xx, fpr_n.fpr, "-o", ms=3.0, lw=1.0, color=INK, mfc=SEM["null"], mec=INK, mew=0.5, zorder=3)
axa.set_xlim(-0.4, len(nn) - 0.6); axa.set_xticks(xx); axa.set_xticklabels([str(int(v)) for v in nn])
axa.set_ylim(0, 0.085); axa.set_yticks([0, 0.025, 0.05, 0.075]); axa.set_yticklabels(["0", "2.5", "5", "7.5"])
axa.set_ylabel("False-positive rate (%)"); axa.set_xlabel("Controls (n)")
axa.text(0.98, 0.04, f"{100*fpr_all:.2f}% overall", transform=axa.transAxes, ha="right", va="bottom",
         fontsize=6, color=INK, fontweight="bold")

# ---- b: power heatmap
cm_rate = LinearSegmentedColormap.from_list("sig", ["#FFFFFF", "#93BDE6", "#0073C2", "#003C67"])
G.slot("b", 54.0, T1, 72.0, 47.0, title="Power rises with n and δ")
axb = G.ax("b", 69.0, T1 + 8.0, 55.0, 29.5)
effs = [1.0, 0.5, 0.25]; ks = sorted(pw.k.unique()); ncols = sorted(pw.n_ctrl.unique())
Z = np.array([[pw[(pw.effect_sd == e_) & (pw.k == k_) & (pw.n_ctrl == n_)].rate_exceed.iloc[0] for n_ in ncols] for e_ in effs for k_ in ks])
axb.imshow(Z, cmap=cm_rate, vmin=0, vmax=1, aspect="auto", interpolation="nearest")
for i in range(Z.shape[0]):
    for j in range(Z.shape[1]):
        axb.text(j, i, f"{100*Z[i, j]:.0f}", ha="center", va="center", fontsize=5, color="white" if Z[i, j] > 0.55 else INK)
axb.set_xlim(-0.5, len(ncols) - 0.5); axb.set_ylim(Z.shape[0] - 0.5, -0.5)
axb.set_xticks(range(len(ncols))); axb.set_xticklabels([str(int(v)) for v in ncols])
axb.set_yticks(range(Z.shape[0])); axb.set_yticklabels([f"{k_}" for _ in effs for k_ in ks], fontsize=5)
axb.text(-0.62, -0.6, "k", ha="right", va="bottom", fontsize=5.5, color=AX, style="italic")
axb.text(-1.9, -0.6, "δ (SD)", ha="center", va="bottom", fontsize=5.5, color=AX)
axb.tick_params(length=0, pad=1.5)
for sp in axb.spines.values(): sp.set_visible(False)
axb.set_xlabel("Samples per group")
for gi, e_ in enumerate(effs):
    yc = gi * len(ks) + (len(ks) - 1) / 2
    axb.text(-1.75, yc, f"{e_:g}", rotation=90, ha="center", va="center", fontsize=5.5, color=INK, clip_on=False,
             transform=axb.transData)
    axb.plot([-1.4, -1.4], [gi * len(ks) - 0.35, gi * len(ks) + len(ks) - 0.65], color=AX, lw=0.6, clip_on=False)
# shared colour bar (b and c)
axcb = G.ax("b", 86.0, T1 + 46.0, 34.0, 1.5); axcb.set_label("b_cbar")
axcb.imshow(np.linspace(0, 1, 256).reshape(1, -1), cmap=cm_rate, aspect="auto", extent=[0, 1, 0, 1])
axcb.set_yticks([]); axcb.set_xticks([0, 0.25, 0.5, 0.75, 1]); axcb.set_xticklabels(["0", "25", "50", "75", "100%"], fontsize=5)
axcb.tick_params(length=1.5, pad=1)
for sp in axcb.spines.values(): sp.set_linewidth(0.4)
axcb.text(-0.02, 0.5, "pass rate, %", transform=axcb.transAxes, ha="right", va="center", fontsize=5, color=AX)

# ---- c: composition-only pass rate, lines with Wilson bands
G.slot("c", 132.0, T1, 46.0, 47.0, title="Composition sets pass")
axc = G.ax("c", 142.0, T1 + 8.0, 31.0, 30.5)
sh_col = {0: SEM["null"], 1: SEM["stromal"], 2: STROMAL["Fibroblast"]}
for s_, d in cagg.groupby("shift"):
    d = d.sort_values("n_ctrl"); xs_ = np.arange(len(d))
    axc.fill_between(xs_, d.lo, d.hi, color=sh_col[s_], alpha=0.2, lw=0)
    axc.plot(xs_, d.rate, "-o", color=sh_col[s_], ms=2.2, lw=1.0)
    axc.text(len(d) - 0.7, d.rate.iloc[-1] + (0.05 if s_ == 0 else 0), f"{s_}", fontsize=5.5, color=sh_col[s_], va="center",
             ha="left", fontweight="bold")
axc.text(len(ncols) - 0.7, 1.06, "shift", fontsize=5, color=AX, ha="left", va="center")
axc.axhline(0.05, color=SEM["q95"], lw=0.6, ls=(0, (3, 1.5)))
axc.set_xlim(-0.4, len(ncols) - 0.6); axc.set_xticks(range(len(ncols))); axc.set_xticklabels([str(int(v)) if i % 2 == 0 or i == len(ncols) - 1 else "" for i, v in enumerate(ncols)])
axc.set_ylim(-0.02, 1.0); axc.set_yticks([0, 0.5, 1.0]); axc.set_yticklabels(["0", "50", "100"])
axc.set_ylabel("Pass rate (%)", labelpad=1); axc.set_xlabel("Controls (n)")
axc.spines["bottom"].set_bounds(0, len(ncols) - 1)

# ---- e: ridgelines of null-corpus counts
G.slot("d", 2.0, T2, 110.0, 58.0, title=f"{int(KA.loc['lenient','observed'])} replicate vs {KA.loc['lenient','null_mean']:.1f} expected by chance (P = {KA.loc['lenient','p_ge_obs']:.3f})")
axe = G.ax("d", 34.0, T2 + 5.0, 77.0, 45.0)
nE = len(E); gap = 1.0; amp = 2.2
for i, (rw, dr) in enumerate(zip(E.itertuples(), Edraws)):
    y0 = (nE - 1 - i) * gap
    cnt = dr["count"].value_counts().reindex(range(0, 32), fill_value=0)
    f_ = cnt.values / cnt.values.max() * 0.82 / amp  # each ridge scaled to its own maximum
    xs = np.repeat(np.arange(-0.5, 32.5, 1.0), 2)[1:-1]; ys = np.repeat(f_, 2)
    axe.fill_between(xs, y0, y0 + ys * amp, color=tint(SEM["null"], 0.35), lw=0, zorder=2 + i * 0.01)
    axe.plot(xs, y0 + ys * amp, color=SEM["null"], lw=0.5, zorder=2 + i * 0.01)
    axe.plot([-0.8, 31.5], [y0, y0], color="#D0D0D0", lw=0.4, zorder=1)
    axe.plot([rw.null_q025, rw.null_q975], [y0 - 0.12, y0 - 0.12], color=SEM["q95"], lw=1.4, solid_capstyle="butt", zorder=4)
    axe.plot(rw.null_mean, y0 - 0.12, "|", ms=4, mew=1.0, color="white", zorder=5)
    sig = rw.p_ge_obs < 0.05
    axe.plot([rw.observed, rw.observed], [y0, y0 + 0.52], color=SIGC, lw=1.0, zorder=6)
    axe.plot(rw.observed, y0 + 0.52, "D", ms=4.6 if i == 0 else 3.8, mfc=SIGC if sig else "white", mec=SIGC if not sig else INK,
             mew=0.4 if sig else 0.9, zorder=7)
    ptxt = f"P = {rw.p_ge_obs:.3f}"
    axe.text(rw.observed + 0.8, y0 + 0.52, f"{rw.observed}/{rw.denominator}  {ptxt}", fontsize=6.5 if i == 0 else 5.5, va="center", ha="left",
             color=SIGC if sig else INK, fontweight="bold" if sig else "normal", zorder=8)
    axe.text(-1.4, y0 + 0.26, rw.row, ha="right", va="center", fontsize=6 if i == 0 else 5.5, color=INK, fontweight="bold" if i == 0 else "normal")
    axe.text(-1.4, y0 - 0.12, f"expected {rw.null_mean:.2f}", ha="right", va="center", fontsize=5, color=AX)
axe.set_xlim(-0.8, 31.5); axe.set_ylim(-0.45, (nE - 1) * gap + 0.95)
axe.set_yticks([]); axe.spines["left"].set_visible(False)
axe.set_xticks([0, 5, 10, 15, 20, 25, 30])
axe.set_xlabel("Replicating signatures per corpus")
lx0, ly0 = 21.2, (nE - 1) * gap - 1.38
for k_, (yy, lab) in enumerate([(4.45, "null corpora"), (3.55, "95% range, mean"), (2.65, "observed")]):
    if k_ == 0: axe.fill_between([lx0 - 0.4, lx0 + 1.6], yy - 0.17, yy + 0.17, color=tint(SEM["null"], 0.35), lw=0)
    elif k_ == 1: axe.plot([lx0 - 0.4, lx0 + 1.6], [yy, yy], color=SEM["q95"], lw=1.4, solid_capstyle="butt")
    else: axe.plot(lx0 + 0.6, yy, "D", ms=3.0, mfc=SIGC, mec=INK, mew=0.4)
    axe.text(lx0 + 2.3, yy, lab, fontsize=5, va="center")

# ---- g: reported vs held-out AUC with marginals
G.slot("f", 2.0, T3, 52.0, 60.0, title="Reported AUCs hold up")
gx0, gy0, gw, gh = 12.0, T3 + 12.0, 36.0, 38.0
axg = G.ax("f", gx0, gy0, gw, gh)
axgt = G.ax("f", gx0, gy0 - 5.2, gw, 4.6); axgr = G.ax("f", gx0 + gw + 0.8, gy0, 4.6, gh)
axgt.set_label("g_top"); axgr.set_label("g_right")
axg.plot([0.38, 1.02], [0.38, 1.02], color=AX, lw=0.6, ls=(0, (3, 1.5)))
axg.scatter(rv.rep_auc_med, rv.obs_ext_auc, s=9, c=SIGC, edgecolors="white", linewidths=0.3, alpha=0.9, zorder=3)
axg.set_xlim(0.38, 1.02); axg.set_ylim(0.38, 1.02); axg.set_xticks([0.4, 0.6, 0.8, 1.0]); axg.set_yticks([0.4, 0.6, 0.8, 1.0])
axg.set_xlabel("Reported AUC (paper median)"); axg.set_ylabel("Held-out AUC (this audit)")
grid_ = np.linspace(0.38, 1.02, 200)
for ax_, v, orient in [(axgt, rv.rep_auc_med, "h"), (axgr, rv.obs_ext_auc, "v")]:
    kd = gaussian_kde(v)(grid_)
    if orient == "h":
        ax_.fill_between(grid_, 0, kd, color=tint(SIGC, 0.6), lw=0); ax_.plot(grid_, kd, color=SIGC, lw=0.7)
        ax_.axvline(np.median(v), color=INK, lw=0.6); ax_.set_xlim(0.38, 1.02)
    else:
        ax_.fill_betweenx(grid_, 0, kd, color=tint(SIGC, 0.6), lw=0); ax_.plot(kd, grid_, color=SIGC, lw=0.7)
        ax_.axhline(np.median(v), color=INK, lw=0.6); ax_.set_ylim(0.38, 1.02)
    ax_.axis("off")
axg.axhline(rv.null_med.median(), color=SEM["null"], lw=0.6, ls=(0, (1, 1)))
axg.text(0.04, 0.96, f"P = {wx.pvalue:.2f}", ha="left", va="top", fontsize=6, color=INK, fontweight="bold", transform=axg.transAxes)

# ---- h: hero circos
HX, HW, HH = 59.0, 119.0, 61.0
G.slot("g", HX, T3, HW, HH, title=f"{int(HT.replicates.sum())} replicate, {n_q10} at q < 0.10")
HD = 54.0
axh = G.ax("g", HX + 50.0, T3 + 4.0, HD, HD, projection="polar"); axh.set_label("h_circos")
axh.set_theta_zero_location("N"); axh.set_theta_direction(-1)
nsig = len(HT); gap_top, gap_mid = 20, 2
slots_total = nsig + gap_top + gap_mid
dth = 2 * np.pi / slots_total
idx = []
for i, r in HT.iterrows():
    k_ = i + gap_top / 2 + (gap_mid if r.stratum == "single" else 0)
    idx.append(k_ * dth + dth / 2)
HT["theta"] = idx
RB, RL = 17.5, 19.5          # spoke base radius and length per 3 decades of upper-tail percentile
RQ0, RQL = 39.5, 5.0         # q track base and length per 1.3 decades
RV0, RV1 = 13.6, 16.2        # variant ring
RLAB = 48.4; RMAX = 61.5
def rspoke(pct): return RB + RL * np.minimum(-np.log10(np.maximum(1 - pct, 0.001)), 3.0) / 3.0
def rq(q): return RQ0 + RQL * np.minimum(-np.log10(q), 1.3) / 1.3
th_all = np.linspace(dth * gap_top / 2, 2 * np.pi - dth * gap_top / 2, 400)
axh.plot(th_all, [RB] * 400, color="#BDBDBD", lw=0.5, zorder=1)
axh.plot(th_all, [rspoke(0.95)] * 400, color=SEM["q95"], lw=0.6, ls=(0, (3, 1.5)), zorder=2)
axh.plot(th_all, [RQ0] * 400, color="#BDBDBD", lw=0.5, zorder=1)
axh.plot(th_all, [rq(0.10)] * 400, color=SEM["q95"], lw=0.5, ls=(0, (1.5, 1.2)), zorder=2)
vcm = ListedColormap(["#EDEDED"] + [tint(SIGC, f) for f in (0.8, 0.65, 0.5, 0.35)] + [SIGC, DARK])
hero_labels = []; hero_text_objs = []; hero_angles = []; lab_req = []
for r in HT.itertuples():
    rep_ = bool(r.replicates)
    vals = [getattr(r, f"pct_{c}") for c in INFC]
    rmax = max(rspoke(v) for v in vals if not np.isnan(v))
    axh.plot([r.theta, r.theta], [RB, rmax], color=SIGC if rep_ else SEM["nonrep"], lw=1.1 if rep_ else 0.7,
             solid_capstyle="butt", zorder=3 if rep_ else 2)
    for c in INFC:
        v = getattr(r, f"pct_{c}")
        if np.isnan(v): continue
        axh.plot(r.theta, rspoke(v), MARKER[c], ms=2.5 if rep_ else 1.9, mfc=SEM[c], mec=INK if rep_ else "none",
                 mew=0.3, zorder=5 if rep_ else 4)
    q = r.q_fisher_B20000
    axh.bar(r.theta, rq(q) - RQ0, bottom=RQ0, width=dth * 0.72, color=DARK if q < 0.10 else "#C8C8C8", lw=0, zorder=3)
    axh.bar(r.theta, RV1 - RV0, bottom=RV0, width=dth * 1.02, color=vcm(r.n_variants / 6.0), lw=0, zorder=2)
    if r.provisional_abstract_only:
        axh.plot(r.theta, RQ0 - 1.4, "o", ms=1.7, mfc="white", mec=INK, mew=0.4, zorder=5)
    if rep_: lab_req.append((r.theta, int(r.sig_id), q))

# fan-out of replicator labels: enforce a minimum arc spacing (> text height) at the label radius, leader lines to spokes
fig.canvas.draw()
_bb = axh.get_window_extent(); _r_pt = RLAB / RMAX * (_bb.width / 2) * 72 / fig.dpi
min_sep = 7.6 / _r_pt   # radians; 5.9 pt > 5.05 pt text height
lab_req.sort()
groups = [[lab_req[0]]]
for item in lab_req[1:]:
    if item[0] - groups[-1][-1][0] < min_sep * 1.05: groups[-1].append(item)
    else: groups.append([item])
placed = []; leaders = []
for g_ in groups:
    th0 = np.array([t for t, _, _ in g_]); n_ = len(g_)
    cen = th0.mean(); new = cen + (np.arange(n_) - (n_ - 1) / 2) * min_sep
    new = np.maximum(new, th0 - 0.0) if False else new
    placed += [(a, b_[1], b_[2], b_[0]) for a, b_ in zip(new, g_)]
for th_lab, sid, q, th_sp in placed:
    deg = np.rad2deg(th_lab)
    rot = 90 - deg if deg <= 180 else 270 - deg
    ha = "left" if deg <= 180 else "right"
    leaders.append(axh.plot([th_sp, th_sp, th_lab], [RQ0 + RQL + 0.4, RLAB - 2.6, RLAB - 0.8], color="#9E9E9E", lw=0.35, zorder=2)[0])
    t_ = axh.text(th_lab, RLAB, str(sid), rotation=rot, rotation_mode="anchor", ha=ha, va="center", fontsize=5.05,
                  color=DARK if q < 0.10 else SIGC, fontweight="bold" if q < 0.10 else "normal")
    hero_labels.append(t_.get_text()); hero_text_objs.append(t_); hero_angles.append(th_lab)
# radial axes in the top gap: percentile (left), q (right)
for pct_, lab in [(0.0, "0"), (0.9, "0.9"), (0.99, "0.99"), (0.999, "0.999")]:
    rr = rspoke(pct_)
    axh.plot([-dth * 0.9, -dth * 0.35], [rr, rr], color=AX, lw=0.5)
    axh.text(-dth * 1.4 - 1.4 / rr, rr - (0.9 if lab == "0.999" else 0), lab, ha="right", va="center", fontsize=5, color=AX)
axh.plot([-dth * 0.35, -dth * 0.35], [RB, rspoke(0.999)], color=AX, lw=0.5)
for q_, lab in [(0.10, "0.1")]:
    rr = rq(q_)
    axh.plot([dth * 0.35, dth * 0.9], [rr, rr], color=AX, lw=0.5)
    axh.text(dth * 1.1 + 0.9 / rr, rr, lab, ha="left", va="center", fontsize=5, color=AX)
axh.plot([dth * 0.35, dth * 0.35], [RQ0, rq(0.05)], color=AX, lw=0.5)
axh.text(-dth * 1.2, rspoke(0.999) + 1.6, "pct", ha="right", va="bottom", fontsize=5, color=AX)
axh.text(dth * 0.35, rq(0.05) + 1.2, "q", ha="center", va="bottom", fontsize=5, color=AX, style="italic")
# stratum arcs + short labels
for st, lab in [("dual", f"both\n{int((HT.stratum=='dual').sum())}"), ("single", f"one\n{int((HT.stratum=='single').sum())}")]:
    tt = HT[HT.stratum == st].theta
    th_ = np.linspace(tt.min() - dth * 0.4, tt.max() + dth * 0.4, 100)
    axh.plot(th_, [12.2] * 100, color=INK, lw=0.9 if st == "dual" else 0.5, solid_capstyle="butt")
    tm = (tt.min() + tt.max()) / 2
    axh.text(tm, 5.4, lab, ha="center", va="center", fontsize=5, color=INK, linespacing=1.05)
axh.set_ylim(0, RMAX); axh.axis("off")
# legends in the free corners of the hero slot
axk2 = G.ax("g", HX + 1.5, T3 + 54.5, 20.0, 1.6); axk2.set_label("h_vcbar")
axk2.imshow(np.arange(7).reshape(1, -1), cmap=vcm, vmin=0, vmax=6, aspect="auto", extent=[-0.5, 6.5, 0, 1])
axk2.set_yticks([]); axk2.set_xticks(range(7)); axk2.tick_params(labelsize=5, length=1.2, pad=1)
for sp in axk2.spines.values(): sp.set_linewidth(0.4)
axk2.set_title("variants (of 6)", fontsize=5, color=INK, loc="center", pad=2)
axk2.set_xticks([0, 3, 6])

# hero legend column (right side of the h slot)
axl = G.ax("g", HX + 0.5, T3 + 8.0, 15.0, 36.0); axl.set_label("h_legend"); axl.axis("off")
axl.set_xlim(0, 16.5); axl.set_ylim(0, 34)
yy_ = 32.8
for kind, lab in [("rep", "replicating"), ("non", "not replicating"), ("c1", "GSE57691"), ("c2", "GSE232911"),
                  ("ab", "abstract only"), ("q95", "null q95"), ("q10", "q = 0.10"), ("qb", "BH q < 0.10")]:
    if kind == "rep": axl.plot([0.3, 2.6], [yy_, yy_], color=SIGC, lw=1.1)
    elif kind == "non": axl.plot([0.3, 2.6], [yy_, yy_], color=SEM["nonrep"], lw=0.7)
    elif kind == "c1": axl.plot(1.45, yy_, "o", ms=2.6, mfc=SEM["GSE57691"], mec=INK, mew=0.3)
    elif kind == "c2": axl.plot(1.45, yy_, "s", ms=2.6, mfc=SEM["GSE232911"], mec=INK, mew=0.3)
    elif kind == "ab": axl.plot(1.45, yy_, "o", ms=1.8, mfc="white", mec=INK, mew=0.4)
    elif kind == "q95": axl.plot([0.3, 2.6], [yy_, yy_], color=SEM["q95"], lw=0.6, ls=(0, (3, 1.5)))
    elif kind == "q10": axl.plot([0.3, 2.6], [yy_, yy_], color=SEM["q95"], lw=0.5, ls=(0, (1.5, 1.2)))
    elif kind == "qb": axl.add_patch(Rectangle((0.6, yy_ - 0.9), 1.7, 1.8, fc=DARK, ec="none"))
    axl.text(3.4, yy_, lab, fontsize=5, va="center", color=INK)
    yy_ -= 4.0

# ---- i: UpSet
IX, IW = 116.0, 62.0
G.slot("e", IX, T2, IW, 58.0, title=f"{n_robust} robust to all six variants")
nU = len(UP)
ix0 = IX + 38.0; iw = IW - 38.0
axi_bar = G.ax("e", ix0, T2 + 5.0, iw, 21.0); axi_bar.set_label("i_bars")
axi_mat = G.ax("e", ix0, T2 + 27.0, iw, 23.0); axi_mat.set_label("i_matrix")
axi_set = G.ax("e", IX + 2.2, T2 + 27.0, 10.0, 23.0); axi_set.set_label("i_setsize")
xs = np.arange(nU)
axi_bar.bar(xs, UP.n_primary, width=0.7, color=SIGC, lw=0, label=f"in primary set ({n_rep})")
axi_bar.bar(xs, UP.n - UP.n_primary, bottom=UP.n_primary, width=0.7, color=SEM["nonrep"], lw=0, label="not in primary set")
axi_bar.legend(loc="upper right", bbox_to_anchor=(1.03, 1.08), fontsize=5, handlelength=0.9, handleheight=0.7, borderaxespad=0.1)
for x_, r in zip(xs, UP.itertuples()):
    axi_bar.text(x_, r.n + 0.25, str(r.n), ha="center", va="bottom", fontsize=5, color=INK)
axi_bar.set_xlim(-0.6, nU - 0.4); axi_bar.set_ylim(0, UP.n.max() * 1.75)
axi_bar.set_xticks([]); axi_bar.spines["bottom"].set_visible(False)
axi_bar.set_ylabel("Signatures"); axi_bar.set_yticks([0, 4, 8, 12])

assert robust_in_engine
vlab = {"rank_matched": "rank, matched", "ssgsea_matched": "ssGSEA, matched", "meanz_matched": "mean z, matched",
        "rank_unmatched": "rank, unmatched", "ssgsea_unmatched": "ssGSEA, unmatched", "meanz_unmatched": "mean z, unmatched"}
ny_ = len(vcols)
for j, v in enumerate(vcols):
    y = ny_ - 1 - j; matched = "unmatched" not in v
    for x_, r in zip(xs, UP.itertuples()):
        if r.combo[j] == "1":
            axi_mat.plot(x_, y, "o", ms=3.6, mfc=SIGC if matched else "white", mec=INK if matched else SIGC,
                         mew=0.4 if matched else 0.9, zorder=3)
        else:
            axi_mat.plot(x_, y, "o", ms=2.2, color="#E0E0E0", zorder=2)
for x_, r in zip(xs, UP.itertuples()):
    ys_on = [ny_ - 1 - j for j in range(ny_) if r.combo[j] == "1"]
    if len(ys_on) > 1:
        axi_mat.plot([x_, x_], [min(ys_on), max(ys_on)], color=SIGC, lw=0.9, zorder=2)
axi_mat.set_xlim(-0.6, nU - 0.4); axi_mat.set_ylim(-0.6, ny_ - 0.4)
axi_mat.set_xticks([]); axi_mat.set_yticks([])
for sp in axi_mat.spines.values(): sp.set_visible(False)
for j, v in enumerate(vcols):
    axi_mat.text(-0.9, ny_ - 1 - j, vlab[v], ha="right", va="center", fontsize=5, color=INK)
for j, v in enumerate(vcols):
    y = ny_ - 1 - j; matched = "unmatched" not in v
    axi_set.barh(y, setsize[v], height=0.55, color=SIGC if matched else "white", edgecolor=SIGC, lw=0.7)
    axi_set.text(setsize[v] + 0.8, y, str(setsize[v]), ha="right", va="center", fontsize=5, color=INK)
axi_set.set_ylim(-0.6, ny_ - 0.4); axi_set.set_xlim(50, 0)
axi_set.set_yticks([]); axi_set.spines["left"].set_visible(False); axi_set.spines["right"].set_visible(False)
axi_set.set_xticks([0, 30]); axi_set.tick_params(labelsize=5)
axi_set.set_xlabel("Set size", fontsize=5.5, labelpad=0.5)

G2 = Grid(height_mm=66)
# ---- d: matched vs unmatched dumbbell
G2.slot("a", 2.0, T1, 80.0, 62.0, title="Unmatched nulls inflate")
axd = G2.ax("a", 16.0, T1 + 6.0, 64.0, 46.0)
_nm = pd.concat([analysis01[analysis01.criterion == "lenient"], analysis01b[analysis01b.criterion == "lenient"]]).null_mean
NULL_LO, NULL_HI = float(_nm.min()), float(_nm.max())  # expected lenient count across null variants A/B and B = 1,000/20,000
axd.axvspan(NULL_LO, NULL_HI, color=SEM["null_band"], lw=0, zorder=0)
axd.text(NULL_HI + 0.9, 0.9, f"null {NULL_LO:.1f}–{NULL_HI:.1f}", ha="left", va="center", fontsize=5, color=AX, rotation=90)
sc_lab = {"rank": "rank", "ssgsea": "ssGSEA", "meanz": "mean z"}
for i_, s_ in enumerate(["rank", "ssgsea", "meanz"]):
    y_ = 2 - i_
    m_ = int(alt[(alt.scoring == s_) & (alt["null"] == "matched")].n_replicating.iloc[0])
    u_ = int(alt[(alt.scoring == s_) & (alt["null"] == "unmatched")].n_replicating.iloc[0])
    axd.plot([m_, u_], [y_, y_], color=SEM["nonrep"], lw=1.6, zorder=2, solid_capstyle="butt")
    axd.plot(m_, y_, "o", ms=3.8, mfc=SIGC, mec=INK, mew=0.4, zorder=3)
    axd.plot(u_, y_, "o", ms=3.8, mfc="white", mec=SIGC, mew=1.0, zorder=3)
    axd.text(m_, y_ - 0.24, str(m_), ha="center", va="top", fontsize=5, color=INK)
    axd.text(u_, y_ - 0.24, str(u_), ha="center", va="top", fontsize=5, color=INK)
axd.set_yticks([2, 1, 0]); axd.set_yticklabels([sc_lab[k] for k in ["rank", "ssgsea", "meanz"]], fontsize=5.5)
axd.set_ylim(-0.75, 3.75); axd.set_xlim(0, 35); axd.set_xticks([0, 10, 20, 30])
axd.tick_params(axis="y", length=0); axd.spines["left"].set_visible(False)
axd.set_xlabel("Replicating")
axd.plot(11.0, 3.45, "o", ms=3.2, mfc=SIGC, mec=INK, mew=0.4); axd.text(13.4, 3.45, "matched", fontsize=5, va="center", color=INK)
axd.plot(11.0, 2.9, "o", ms=3.2, mfc="white", mec=SIGC, mew=0.9); axd.text(13.4, 2.9, "unmatched", fontsize=5, va="center", color=INK)

# ---- f: observed = expected + excess (stacked bars)
G2.slot("b", 92.0, T1, 86.0, 62.0, title="Excess is dual-cohort")
axf = G2.ax("b", 103.0, T1 + 6.0, 72.0, 44.0); axf.set_label("f_bars")
ED = E[E.B == "1000"].set_index("criterion")
rows_f = [("all", ED.loc["lenient"]), ("dual", ED.loc["lenient_dual"]), ("single", ED.loc["lenient_single"])]
assert ED.loc["lenient_dual"].observed + ED.loc["lenient_single"].observed == ED.loc["lenient"].observed
FD = pd.DataFrame([{"stratum": k_, "observed": int(r.observed), "denominator": int(r.denominator), "expected": r.null_mean,
                    "excess": r.observed - r.null_mean, "P": r.p_ge_obs} for k_, r in rows_f])
write_src(FD, "fig2f_observed_expected_excess")
exc_col = {"all": SIGC, "dual": SIGC, "single": SEM["nonrep"]}
for i_, r in FD.iterrows():
    axf.bar(i_, r.expected, width=0.66, color=tint(SEM["null"], 0.25), lw=0, zorder=2)
    axf.bar(i_, r.excess, bottom=r.expected, width=0.66, color=exc_col[r.stratum], lw=0, zorder=2)
    axf.text(i_, r.expected / 2, f"{r.expected:.2f}", ha="center", va="center", fontsize=5, color=INK)
    if r.excess > 1.6:
        axf.text(i_, r.expected + r.excess / 2, f"+{r.excess:.2f}", ha="center", va="center", fontsize=5,
                 color="white" if exc_col[r.stratum] == SIGC else INK, fontweight="bold")
    else:
        axf.text(i_ + 0.36, r.expected + r.excess / 2, f"+{r.excess:.2f}", ha="left", va="center", fontsize=5, color=INK)
    axf.text(i_, r.observed + 0.4, f"{r.observed}/{r.denominator}", ha="center", va="bottom", fontsize=6, color=INK,
             fontweight="bold")
    axf.text(i_, -0.13, f"P = {r.P:.3f}", transform=axf.get_xaxis_transform(), ha="center", va="top", fontsize=5, color=SIGC if r.P < 0.05 else AX)
axf.set_xticks(range(len(FD))); axf.set_xticklabels(["all", "dual-\ncohort", "single-\ncohort"], fontsize=5.5)
axf.set_xlim(-0.5, len(FD) - 0.4); axf.set_ylim(0, FD.observed.max() * 1.15)
axf.set_ylabel("Replicating signatures", labelpad=1); axf.tick_params(axis="x", length=0); axf.set_yticks([0, 5, 10, 15])


for _e in ("pdf","png"): G2.fig.savefig(OUT+"/figS5_replication_support."+_e, **({"dpi":600} if _e=="png" else {}))
paths = save(G, STEM)
rep = run_audits(G, STEM, rows=[["a", "b", "c", "d"], ["e", "f"], ["g", "h", "i"]], cols=[["a", "e", "g"]],
                 align_axes=[axi_bar, axi_mat, axi_set], align_ids=["i_bars", "i_matrix", "i_setsize"],
                 align_row_groups=[["i_matrix", "i_setsize"]], align_col_groups=[["i_bars", "i_matrix"]],
                 exemptions=[{"panels": ["i_matrix", "i_setsize"], "checks": ["panel-width", "horizontal-gutter"],
                              "reason": "UpSet set-size bars are narrower than the intersection matrix by design"}],
                 ignore_pairs=[(a_, b_) for a_ in hero_labels for b_ in hero_labels + ["0", "0.9", "0.99", "0.999", "1", "0.1", "pct", "q"] if a_ != b_],
                 pdf_exempt_texts=hero_labels, rotated_check=rotated_label_check(axh, hero_text_objs, RLAB, hero_angles),
                 stroke_check=rotated_text_vs_lines(fig, hero_text_objs, leaders))
print(json.dumps({k: (v.get("pass") if isinstance(v, dict) else v) for k, v in rep.items()}))
json.dump({"fpr_all": fpr_all, "n_null_reps": n_null, "n_sim_total": NREPS_TOTAL, "obs_lenient": int(KA.loc["lenient", "observed"]),
           "exp_lenient": KA.loc["lenient", "null_mean"], "excess_lenient": [KA.loc["lenient", c] for c in ("excess", "excess_lo", "excess_hi")],
           "exp_strict": KA.loc["strict", "null_mean"], "rows_e": E.to_dict("records"), "donut_f": FD.to_dict("records"), "null_range": [NULL_LO, NULL_HI],
           "n_q10": n_q10, "n_q05": n_q05, "q10_ids": [int(i) for i in fq.index[fq.q_fisher < 0.10]],
           "n_robust": n_robust, "n_any": n_any, "robust_in_engine": robust_in_engine, "set_sizes": setsize,
           "rep_med": rv.rep_auc_med.median(), "ext_med": rv.obs_ext_auc.median(), "null_med": rv.null_med.median(), "wilcoxon_p": wx.pvalue,
           "alt": alt[["scoring", "null", "n_replicating"]].to_dict("records"), "n_dual": int((HT.stratum == "dual").sum()),
           "n_single": int((HT.stratum == "single").sum())},
          open(f"{OUT}/{STEM}.numbers.json", "w"), indent=1, default=str)
