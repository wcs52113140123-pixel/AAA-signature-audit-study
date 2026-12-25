"""Supplementary Fig. S1 (publication = dense publication layout with the publication palette) — calibration detail and sensitivity.
Letters unchanged (manuscript publication): a cohort AUCs, b alternative rules, c FPR by factor, d subsampled q95, e size.
a  per-cohort signature AUC vs matched-null medians and q95, six LOCO cohorts (uninformative cohorts shaded)
b  real-cohort informativeness curve: null q95 vs n per group (subsampled), 4- and 10-gene sets
c  replication rate by signature-size stratum (Wilson 95% CI)
d  replication count under alternative rules / null draws / cohort sets
e  simulated false-positive rate across signature size, case:control ratio and composition shift
"""
import sys, json, re
import numpy as np, pandas as pd
sys.path.insert(0, "fig_publication")
from plot_common import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

setup()
R = ROOT; A = f"{R}/processed/audit"; A2 = f"{A}/phase2"; STEM = "figS1_calibration_publication"
INK, AX = SEM["ink"], SEM["axis"]

loco = pd.read_csv(f"{A}/audit_primary_loco.csv")
ps = pd.read_csv(f"{A}/per_signature_primary_summary.csv").set_index("sig_id")
inf = pd.read_csv(f"{A}/cohort_null_informativeness.csv").set_index("heldout")
gsz = pd.read_csv(f"{ROOT}/processed/figure_inputs/source_data/prep/loco_cohort_group_sizes.csv").set_index("cohort")
d_a = loco[loco.external & loco.auc.notna()].copy()
d_a["replicates"] = d_a.sig_id.map(ps.replicates.astype(bool)).astype("boolean").fillna(False).astype(bool)
write_csv(d_a, "figS1a_loco_external_auc")
ic = pd.read_csv(f"{A}/informativeness_curve_summary.csv"); write_csv(ic, "figS1d_informativeness_curve_summary")
sz_txt = open(f"{A}/sens_signature_size.txt").read()
fisher_p = float(re.search(r"Fisher p:\s*([\d.]+)", sz_txt).group(1)); rho = float(re.search(r"Spearman size vs pct:\s*(-?[\d.]+)", sz_txt).group(1))
ng = loco.groupby("sig_id").n_genes.first()
ps["n_genes"] = ng.reindex(ps.index)
ps["size_bin"] = pd.cut(ps.n_genes, [0, 3, 5, 1000], labels=["1–3", "4–5", "≥6"])
szt = ps.groupby("size_bin", observed=True).agg(n=("replicates", "size"), k=("replicates", "sum")).reset_index()
szt["rate"], szt["lo"], szt["hi"] = wilson(szt.k, szt.n)
write_csv(szt, "figS1e_replication_by_size")
analysis01 = pd.read_csv(f"{A2}/analysis01_replication_vs_null_corpora.csv"); analysis01b = pd.read_csv(f"{A2}/analysis01_replication_vs_null_corpora_B20000.csv")
def kr(tab, v, c):
    r = tab[(tab.null_variant == v) & (tab.criterion == c)].iloc[0]
    return dict(observed=int(r.observed), den=int(r.denominator), null_mean=r.null_mean, lo=r.null_q025, hi=r.null_q975, p=r.p_ge_obs)
ex183 = open(f"{A}/sens_excl_GSE183464/summary.txt").read()
m183 = re.search(r"replicate\s+(\d+)\s*/\s*(\d+)", ex183)
unr = open(f"{A}/sens_unrestricted.txt").read()
mun = re.search(r"protocol as written\):\s*(\d+)\s*/\s*(\d+)", unr)
rows = [("Primary (lenient), B = 1,000", kr(analysis01, "A", "lenient")),
        ("Lenient, B = 20,000", kr(analysis01b, "A", "lenient")),
        ("Lenient, shared-null variant", kr(analysis01, "B", "lenient")),
        ("Strict, B = 1,000", kr(analysis01, "A", "strict")),
        ("q99 rule, B = 1,000", kr(analysis01, "A", "q99")),
        ("q99 rule, B = 20,000", kr(analysis01b, "A", "q99")),
        ("Stouffer BH q < 0.10, B = 1,000", kr(analysis01, "A", "stouffer_q10")),
        ("Excluding GSE183464 (lenient)", dict(observed=int(m183.group(1)), den=int(m183.group(2)), null_mean=np.nan, lo=np.nan, hi=np.nan, p=np.nan)),
        ("All external cohorts, unrestricted", dict(observed=int(mun.group(1)), den=int(mun.group(2)), null_mean=np.nan, lo=np.nan, hi=np.nan, p=np.nan))]
D = pd.DataFrame([dict(rule=a, **b) for a, b in rows]); write_csv(D, "figS1b_alternative_rules")
sim = pd.read_csv(f"{A2}/analysis14_simulation_summary.csv"); nr = sim[sim.scenario == "null_random"]
E = []
for fac in ["k", "ratio", "shift"]:
    g = nr.assign(e=nr.rate_exceed * nr.reps).groupby(fac)[["e", "reps"]].sum().reset_index()
    for _, r in g.iterrows():
        E.append(dict(factor=fac, level=r[fac], reps=int(r.reps), n_exceed=int(round(r.e))))
E = pd.DataFrame(E); E["fpr"], E["lo"], E["hi"] = wilson(E.n_exceed, E.reps); write_csv(E, "figS1c_fpr_by_factor")

from matplotlib.patches import Rectangle
from matplotlib.patches import Rectangle
# ------------------------------------------------------------------ figure
H = 82
G = Grid(height_mm=H)
T1, T2 = 1.0, 43.0
order = sorted(inf.index, key=lambda c: (inf.loc[c, "null_q95_median"] < 1, gsz.loc[c, ["n_case", "n_ctrl"]].min()))
SIGC = SEM["signature"]
# ---- a: per-cohort strips with boxes
G.slot("a", 2.0, T1, 104.0, 40.0, title="Held-out AUC by cohort")
axa = G.ax("a", 10.0, T1 + 6.0, 95.0, 26.5)
rng = np.random.default_rng(3)
for i, c in enumerate(order):
    x0 = i * 2.25
    d = d_a[d_a.heldout == c]
    uninf = inf.loc[c, "null_q95_median"] >= 1
    j = rng.uniform(-0.32, 0.32, len(d))
    axa.scatter(x0 + j, d.null_median, s=3.2, color=SEM["null"], alpha=0.55, edgecolors="none", zorder=1)
    axa.scatter(x0 + 1 + j[~d.replicates.values], d.auc[~d.replicates], s=4, color=SEM["nonrep"], edgecolors="none", zorder=2)
    axa.scatter(x0 + 1 + j[d.replicates.values], d.auc[d.replicates], s=6.5, color=SIGC, edgecolors=INK, linewidths=0.35, zorder=3)
    for xx, v in [(x0, d.null_median.values), (x0 + 1, d.auc.values)]:
        q1, md, q3 = np.percentile(v, [25, 50, 75])
        axa.add_patch(Rectangle((xx - 0.38, q1), 0.76, q3 - q1, fc="none", ec=INK, lw=0.5, zorder=4))
        axa.plot([xx - 0.38, xx + 0.38], [md, md], color=INK, lw=0.9, zorder=5)
    q = inf.loc[c, "null_q95_median"]
    axa.plot([x0 - 0.45, x0 + 1.45], [q, q], color=SEM["q95"], lw=0.8, ls=(0, (3, 1.5)), zorder=6)
    axa.text(x0 + 0.5, 1.04, "q95 = 1" if uninf else f"q95 = {q:.2f}", ha="center", va="bottom", fontsize=5, color=AX)
    n_ = gsz.loc[c, ["n_case", "n_ctrl"]].astype(int)
    axa.text(x0 + 0.5, -0.115, c, transform=axa.get_xaxis_transform(), ha="center", va="top", fontsize=5.5,
             color=SEM[c] if c in ("GSE57691", "GSE232911") else INK)
    axa.text(x0 + 0.5, -0.215, f"{n_.n_case} vs {n_.n_ctrl}", transform=axa.get_xaxis_transform(), ha="center", va="top", fontsize=5, color=AX)
axa.set_xticks([i * 2.25 + k for i in range(len(order)) for k in (0, 1)])
axa.set_xticklabels(["null", "sig."] * len(order), fontsize=5)
axa.set_xlim(-0.6, (len(order) - 1) * 2.25 + 1.6); axa.set_ylim(0, 1.1)
axa.axhline(0.5, color=SEM["null_band"], lw=0.6, zorder=0)
axa.set_ylabel("Held-out AUC"); axa.spines["left"].set_bounds(0, 1); axa.set_yticks([0, 0.5, 1.0])
# in-axes key (lower left, empty region)
for k_, (lab, kind) in enumerate([("replicating", "rep"), ("not replicating", "non"), ("matched-null median", "nul"), ("median null q95", "q95")]):
    xk, yk = -0.35 + (k_ % 2) * 2.9, 0.19 - (k_ // 2) * 0.12
    if kind == "rep": axa.scatter([xk], [yk], s=6.5, color=SIGC, edgecolors=INK, linewidths=0.35)
    elif kind == "non": axa.scatter([xk], [yk], s=4, color=SEM["nonrep"], edgecolors="none")
    elif kind == "nul": axa.scatter([xk], [yk], s=4, color=SEM["null"], edgecolors="none")
    else: axa.plot([xk - 0.18, xk + 0.18], [yk, yk], color=SEM["q95"], lw=0.8, ls=(0, (3, 1.5)))
    axa.text(xk + 0.3, yk, lab, fontsize=5, va="center")

# ---- b: alternative rules (forest)
G.slot("b", 109.0, T1, 69.0, 40.0, title="Alternative rules and null draws")
axd = G.ax("b", 141.0, T1 + 6.0, 31.0, 28.0)
yy = np.arange(len(D))[::-1]
short = {"Primary (lenient), B = 1,000": "Primary, B = 1,000", "Lenient, B = 20,000": "Lenient, B = 20,000",
         "Lenient, shared-null variant": "Shared-null variant", "Strict, B = 1,000": "Strict", "q99 rule, B = 1,000": "q99, B = 1,000",
         "q99 rule, B = 20,000": "q99, B = 20,000", "Stouffer BH q < 0.10, B = 1,000": "Stouffer q < 0.10",
         "Excluding GSE183464 (lenient)": "Excl. GSE183464", "All external cohorts, unrestricted": "Unrestricted"}
for y, r in zip(yy, D.itertuples()):
    if not np.isnan(r.lo):
        axd.plot([r.lo, r.hi], [y, y], color=SEM["null"], lw=2.6, solid_capstyle="butt")
        axd.plot(r.null_mean, y, "|", ms=5, mew=1.0, color=SEM["q95"])
        sig_ = r.p < 0.05; ptxt = f"{r.p:.3f}"
    else:
        sig_ = None; ptxt = "–"
    face = SIGC if sig_ else "white"
    axd.plot(r.observed, y, "o", ms=3.6, mfc=face, mec=INK if sig_ else SIGC, mew=0.4 if sig_ else 0.8)
    axd.text(1.04, y, ptxt, transform=axd.get_yaxis_transform(), fontsize=5, va="center")
axd.text(1.04, len(D) - 0.4, "P", transform=axd.get_yaxis_transform(), fontsize=5, fontstyle="italic", va="bottom")
axd.set_yticks(yy); axd.set_yticklabels([f"{short[r.rule]}  {r.observed}/{r.den}" for r in D.itertuples()], fontsize=5)
axd.tick_params(axis="y", length=0)
axd.set_xlim(-0.5, 20); axd.set_ylim(-0.6, len(D) - 0.2); axd.set_xticks([0, 10, 20])
axd.set_xlabel("Replicating signatures", labelpad=1)

# ---- c: FPR by design factor (tile heatmap)
G.slot("c", 2.0, T2, 52.0, 38.0, title="FPR by design factor")
axe = G.ax("c", 22.0, T2 + 5.0, 31.0, 23.0); axe.set_label("c_tiles")
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
cmd = LinearSegmentedColormap.from_list("div", PAL["continuous"]["diverging"])
nrm = TwoSlopeNorm(vcenter=0.05, vmin=0.03, vmax=0.07)
fac_lab = {"k": "genes", "ratio": "case:control", "shift": "comp. shift"}
for ri, fac in enumerate(["k", "ratio", "shift"]):
    d = E[E.factor == fac]
    for ci_, r in enumerate(d.itertuples()):
        cc_ = to_hex(cmd(nrm(r.fpr))).upper(); ALLOWED.add(cc_)
        axe.add_patch(Rectangle((ci_ - 0.47, ri - 0.45), 0.94, 0.9, fc=cc_, ec="none"))
        axe.text(ci_, ri - 0.13, f"{100*r.fpr:.1f}", ha="center", va="center", fontsize=5.5, color=INK, fontweight="bold")
        lev = f"{r.level:g}" if fac != "ratio" else f"{r.level:g}:1"
        axe.text(ci_, ri + 0.25, lev, ha="center", va="center", fontsize=5, color=AX)
    axe.text(-0.6, ri, fac_lab[fac], ha="right", va="center", fontsize=5.5, color=INK)
axe.set_xlim(-0.55, 3.55); axe.set_ylim(2.55, -0.55); axe.axis("off")
axcb = G.ax("c", 22.0, T2 + 31.0, 22.0, 1.5); axcb.set_label("c_cbar")
axcb.imshow(np.linspace(0, 1, 256).reshape(1, -1), cmap=cmd, aspect="auto", extent=[0.03, 0.07, 0, 1])
axcb.set_yticks([]); axcb.set_xticks([0.03, 0.05, 0.07]); axcb.set_xticklabels(["3", "5", "7%"], fontsize=5)
axcb.tick_params(length=1.2, pad=1)
for sp in axcb.spines.values(): sp.set_linewidth(0.4)
axcb.text(-0.06, 0.5, "FPR", transform=axcb.transAxes, ha="right", va="center", fontsize=5, color=AX)

# ---- d: subsampled informativeness (lines)
G.slot("d", 57.0, T2, 64.0, 38.0, title="Subsampled null q95")
axb = G.ax("d", 67.0, T2 + 5.0, 52.0, 26.0)
axb.axhline(1.0, color=SEM["q95"], lw=0.6, ls=(0, (3, 1.5)), zorder=0)
for c in ["GSE57691", "GSE232911"]:
    for sz, ls in [(4, "-"), (10, (0, (2.5, 1.2)))]:
        d = ic[(ic.cohort == c) & (ic.sig_size == sz)].sort_values("n_per_group")
        axb.plot(d.n_per_group, d.null_q95, ls=ls, color=SEM[c], lw=1.0)
        axb.plot(d.n_per_group, d.null_q95, MARKER[c], ms=3.0, mfc=SEM[c] if sz == 4 else "white", mec=SEM[c], mew=0.7)
axb.set_xlabel("Samples per group", labelpad=1); axb.set_ylabel("Null q95 AUC")
axb.set_ylim(0.915, 1.008); axb.set_xticks(sorted(ic.n_per_group.unique())); axb.set_xlim(2.6, 10.4)
axb.spines["bottom"].set_bounds(3, 10)
for k_, (c, lab) in enumerate([("GSE57691", "GSE57691"), ("GSE232911", "GSE232911")]):
    yk = 0.958 - k_ * 0.0105
    axb.plot([3.0, 3.6], [yk, yk], color=SEM[c], lw=1.0); axb.plot(3.3, yk, MARKER[c], ms=2.8, mfc=SEM[c], mec=SEM[c])
    axb.text(3.8, yk, lab, fontsize=5, va="center", color=SEM[c])
axb.plot([3.0, 3.6], [0.937, 0.937], color=AX, lw=1.0); axb.text(3.8, 0.937, "4 genes", fontsize=5, va="center")
axb.plot([3.0, 3.6], [0.9265, 0.9265], color=AX, lw=1.0, ls=(0, (2.5, 1.2))); axb.text(3.8, 0.9265, "10 genes", fontsize=5, va="center")

# ---- e: replication by signature size (bar + Wilson CI)
G.slot("e", 124.0, T2, 54.0, 38.0, title="Replication by size")
axc = G.ax("e", 134.0, T2 + 5.0, 42.0, 26.0); axc.set_label("e_bars")
xs_ = np.arange(len(szt))
axc.bar(xs_, szt.rate, width=0.62, color=tint(SIGC, 0.35), lw=0, zorder=2)
axc.errorbar(xs_, szt.rate, yerr=[szt.rate - szt.lo, szt.hi - szt.rate], fmt="none", ecolor=INK, elinewidth=0.6, capsize=1.8, zorder=3)
for x_, r in zip(xs_, szt.itertuples()):
    axc.text(x_, r.hi + 0.02, f"{int(r.k)}/{int(r.n)}", ha="center", va="bottom", fontsize=5.5, color=INK)
axc.set_xticks(xs_); axc.set_xticklabels([f"{b}" for b in szt.size_bin], fontsize=5.5); axc.set_xlabel("Genes per signature", labelpad=1)
axc.set_ylim(0, 0.55); axc.set_yticks([0, 0.25, 0.5]); axc.set_yticklabels(["0", "25", "50"]); axc.set_ylabel("Replicating (%)")
axc.set_xlim(-0.55, len(szt) - 0.45)
axc.text(0.98, 0.98, f"Fisher P = {fisher_p:.2f}", transform=axc.transAxes, ha="right", va="top", fontsize=5.5, fontweight="bold")

save(G, STEM)
rep = run_audits(G, STEM, rows=[["a", "b"], ["c", "d", "e"]], cols=[["a", "c"]],
                 align_axes=[axb, axc], align_ids=["d", "e"], align_row_groups=[["d", "e"]], exemptions=[])
json.dump({"size": szt.to_dict("records"), "fisher_p": fisher_p, "rho": rho, "rules": D.to_dict("records"),
           "fpr_by_factor": E.to_dict("records")}, open(f"{OUT}/{STEM}.numbers.json", "w"), indent=1, default=str)
