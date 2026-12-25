"""Supplementary Fig. S2 (publication = dense publication layout with the publication palette; letters unchanged) — within-AAA tasks are null, including wall stress after the defect fix.
a  per task: distribution of signature percentiles vs matched null (uniform expected under no signal); exceedances
b  GSE205071 wall stress across the five analysis variants: exceedances of null q95 vs 5% expectation; min BH q
c  per-signature unpaired wall-stress AUC with vs without the constant-column sample (patient 15_007)
"""
import sys, json, re
import numpy as np, pandas as pd
sys.path.insert(0, "fig_publication")
from plot_common import *
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

setup()
R = ROOT; A = f"{R}/processed/audit"; A2 = f"{A}/phase2"; STEM = "figS2_withinaaa_publication"
INK, AX = SEM["ink"], SEM["axis"]

wt = pd.read_csv(f"{A}/audit_within_aaa_tasks.csv")
un = pd.read_csv(f"{A2}/followup2_wallstress_unpaired.csv")
pa = pd.read_csv(f"{A2}/followup2_wallstress_paired.csv"); pf = pd.read_csv(f"{A2}/followup2_wallstress_paired_fix14010.csv")
summ = pd.read_csv(f"{A2}/followup2_wallstress_summary.csv")
log = open(f"{A}/summary_log.txt").read()
# robust parse of the two-part data.table print: task rows then fdr rows in the same order
tasks_log = re.findall(r"\d+:\s+(\w+_GSE\d+)\s+(\d+)\s+([\d.]+)\s+([\d.]+)\s+(\d+)", log)
fdr_rows = re.findall(r"^\s*\d+:\s+(\d+)\s+(\d+)\s*$", log, flags=re.M)
log_tab = pd.DataFrame([dict(task=t[0], n=int(t[1]), exceed_q95_log=int(t[4]), below_q05_log=int(f[0]), fdr_lt_0_1_log=int(f[1]))
                        for t, f in zip(tasks_log[:3], fdr_rows[:3])])
panels = [("rupture_GSE98278", "Rupture vs elective (GSE98278)", wt[wt.task == "rupture_GSE98278"].assign(pct=lambda d: d.pct_vs_null)),
          ("large_vs_small_GSE57691", "Large vs small AAA (GSE57691)", wt[wt.task == "large_vs_small_GSE57691"].assign(pct=lambda d: d.pct_vs_null)),
          ("wall_unpaired_excl15007", "Wall stress, unpaired (GSE205071)", un[un.variant == "excl_15_007"].assign(pct=lambda d: d.pct_vs_null)),
          ("wall_paired_fix", "Wall stress, paired (GSE205071)", pf.assign(pct=lambda d: d.pct, auc=lambda d: d.frac_pairs_higher))]
A_rows = []
for key, lab, d in panels:
    d = d[d.auc.notna()]
    A_rows.append(dict(task=key, label=lab, n=len(d), exceed_q95=int((d.auc > d.null_q95).sum()), expected=0.05 * len(d)))
At = pd.DataFrame(A_rows)
write_csv(pd.concat([d.assign(panel=k)[["panel", "sig_id", "auc", "null_q95", "pct"]] for k, _, d in panels]), "figS2a_percentiles")
write_csv(At.merge(log_tab, on="task", how="left"), "figS2a_task_summary")
write_csv(summ, "figS2b_wallstress_variants")
cmp_ = un.pivot(index="sig_id", columns="variant", values="auc").dropna()
write_csv(cmp_.reset_index(), "figS2c_unpaired_auc_original_vs_excl")

from matplotlib.patches import Rectangle
H = 70
G = Grid(height_mm=H)
T1, T2 = 1.0, 35.0
SIGC = SEM["signature"]
# ---- a: four percentile histograms
G.slot("a", 2.0, T1, 176.0, 32.0, title="Percentiles vs matched null, four within-AAA tasks")
pw = 38.5; gap = 4.0; x0a = 11.0
axs = []
bins = np.linspace(0, 1, 11)
for i, ((key, lab, d), row) in enumerate(zip(panels, At.itertuples())):
    ax = G.ax("a", x0a + i * (pw + gap), T1 + 7.5, pw, 18.5); ax.set_label(f"a{i+1}"); axs.append(ax)
    d = d[d.auc.notna()]
    cnt, _ = np.histogram(d.pct.clip(0, 0.9999), bins=bins)
    cols = [tint(SIGC, 0.45)] * 9 + [SIGC]
    ax.bar(bins[:-1] + 0.05, cnt, width=0.094, color=cols, lw=0)
    ax.axhline(len(d) / 10, color=SEM["q95"], lw=0.6, ls=(0, (3, 1.5)))
    ax.set_xlim(0, 1); ax.set_ylim(0, 25); ax.set_xticks([0, 0.5, 1]); ax.set_xticklabels(["0", "0.5", "1"]); ax.set_yticks([0, 10, 20])
    if i > 0: ax.set_yticklabels([])
    else: ax.set_ylabel("Signatures")
    ax.set_title(lab, fontsize=5.5, pad=2, loc="center")
    ax.text(0.97, 0.97, f"{row.exceed_q95}/{row.n} > q95", transform=ax.transAxes, va="top", ha="right", fontsize=5.5, fontweight="bold")
    ax.set_xlabel("Percentile", labelpad=0.5, fontsize=5.5)

# ---- b: wall-stress variants — per-signature percentile strips (exceedances dark)
G.slot("b", 2.0, T2, 80.0, 34.0, title="Wall-stress variants, per signature")
axb = G.ax("b", 33.0, T2 + 5.5, 35.0, 22.5)
vlab = {("unpaired_eval_task", "original"): "Unpaired, original",
        ("unpaired_eval_task", "excl_15_007"): "Unpaired, excl. 15_007",
        ("paired_within_patient", "original"): "Paired, original",
        ("paired_within_patient", "excl_15_007"): "Paired, excl. 15_007",
        ("paired_within_patient", "excl_15_007_fix14010"): "Paired, + 14_010 fix"}
src_b = {("unpaired_eval_task", "original"): un[un.variant == "original"].assign(val=lambda d: d.auc, pp=lambda d: d.pct_vs_null),
         ("unpaired_eval_task", "excl_15_007"): un[un.variant == "excl_15_007"].assign(val=lambda d: d.auc, pp=lambda d: d.pct_vs_null),
         ("paired_within_patient", "original"): pa[pa.variant == "original"].assign(val=lambda d: d.frac_pairs_higher, pp=lambda d: d.pct),
         ("paired_within_patient", "excl_15_007"): pa[pa.variant == "excl_15_007"].assign(val=lambda d: d.frac_pairs_higher, pp=lambda d: d.pct),
         ("paired_within_patient", "excl_15_007_fix14010"): pf.assign(val=lambda d: d.frac_pairs_higher, pp=lambda d: d.pct)}
yy = np.arange(len(summ))[::-1]
rngb = np.random.default_rng(11); strip_rows = []
for y, r in zip(yy, summ.itertuples()):
    d = src_b[(r.analysis, r.variant)].dropna(subset=["val"])
    ex = (d.val > d.null_q95).values
    assert int(ex.sum()) == int(r.exceed_q95), (r.analysis, r.variant, ex.sum(), r.exceed_q95)
    fixed = r.variant != "original"
    j = rngb.uniform(-0.3, 0.3, len(d))
    axb.scatter(d.pp.values[~ex], y + j[~ex], s=2.6, color=tint(SIGC, 0.55) if fixed else "white", edgecolors=SIGC if not fixed else "none",
                linewidths=0.35, zorder=2)
    axb.scatter(d.pp.values[ex], y + j[ex], s=6, color=SIGC, edgecolors=INK, linewidths=0.35, zorder=3)
    axb.text(1.03, y, f"{int(r.exceed_q95)}", transform=axb.get_yaxis_transform(), va="center", fontsize=5, fontweight="bold")
    axb.text(1.22, y, f"{r.min_fdr:.2f}", transform=axb.get_yaxis_transform(), va="center", fontsize=5)
    strip_rows.append(d.assign(row=vlab[(r.analysis, r.variant)], exceeds=ex)[["row", "sig_id", "val", "null_q95", "pp", "exceeds"]])
write_csv(pd.concat(strip_rows), "figS2b_wallstress_per_signature")
axb.axvline(0.95, color=SEM["q95"], lw=0.6, ls=(0, (3, 1.5)), zorder=1)
axb.text(1.0, len(summ) - 0.45, "> q95", transform=axb.get_yaxis_transform(), va="bottom", fontsize=5, fontstyle="italic")
axb.text(1.22, len(summ) - 0.45, "min q", transform=axb.get_yaxis_transform(), va="bottom", fontsize=5, fontstyle="italic")
axb.set_yticks(yy); axb.set_yticklabels([vlab[(r.analysis, r.variant)] for r in summ.itertuples()], fontsize=5)
axb.tick_params(axis="y", length=0)
axb.set_xlim(0, 1.0); axb.set_ylim(-0.5, len(summ) - 0.5); axb.set_xticks([0, 0.5, 0.95]); axb.set_xticklabels(["0", "0.5", "0.95"])
axb.set_xlabel(f"Percentile vs matched null (n = {int(summ.n.iloc[0])})", labelpad=1)

# ---- c: unpaired AUC original vs excl + ΔAUC histogram
cmp_["delta"] = cmp_["excl_15_007"] - cmp_["original"]
rho = cmp_["original"].corr(cmp_["excl_15_007"], method="spearman")
d_med = cmp_["delta"].median()
G.slot("c", 85.0, T2, 93.0, 34.0, title="Effect of removing the constant sample")
axc = G.ax("c", 95.0, T2 + 5.5, 34.0, 22.5); axc.set_label("c_scatter")
axc.plot([0.2, 0.72], [0.2, 0.72], color=AX, lw=0.6, ls=(0, (3, 1.5)))
axc.axhline(0.5, color=SEM["null_band"], lw=0.6); axc.axvline(0.5, color=SEM["null_band"], lw=0.6)
axc.scatter(cmp_["original"], cmp_["excl_15_007"], s=8, color=SIGC, edgecolors="white", linewidths=0.2, alpha=0.9)
axc.set_xlim(0.2, 0.72); axc.set_ylim(0.2, 0.72); axc.set_xticks([0.2, 0.4, 0.6]); axc.set_yticks([0.2, 0.4, 0.6])
axc.set_xlabel("AUC, original", labelpad=1); axc.set_ylabel("AUC, excl. 15_007")
axc.text(0.04, 0.96, f"ρ = {rho:.2f}", transform=axc.transAxes, va="top", fontsize=5.5, fontweight="bold")
axh = G.ax("c", 139.0, T2 + 5.5, 37.0, 22.5); axh.set_label("c_delta")
bins_d = np.arange(-0.1, 0.1251, 0.025)
cnt, _ = np.histogram(cmp_["delta"], bins=bins_d)
axh.bar(bins_d[:-1] + 0.0125, cnt, width=0.0235, color=tint(SIGC, 0.45), lw=0)
axh.axvline(0, color=AX, lw=0.6, ls=(0, (3, 1.5))); axh.axvline(d_med, color=INK, lw=1.0)
axh.text(d_med + 0.006, cnt.max() * 1.02, f"median {d_med:+.3f}", fontsize=5, va="top", ha="left")
axh.set_xlim(-0.1, 0.125); axh.set_xticks([-0.1, 0, 0.1]); axh.set_xlabel("ΔAUC (excl. − original)", labelpad=1); axh.set_ylabel("Signatures")
write_csv(cmp_.reset_index(), "figS2c_unpaired_auc_original_vs_excl")

save(G, STEM)
ids = ["a1", "a2", "a3", "a4"]
rep = run_audits(G, STEM, rows=[["b", "c"]], cols=[["a", "b"]], align_axes=axs + [axc, axh], align_ids=ids + ["c1", "c2"],
                 align_row_groups=[ids, ["c1", "c2"]],
                 exemptions=[{"panels": ["c1", "c2"], "checks": ["panel-width", "horizontal-gutter"], "reason": "scatter and Δ histogram differ in width by design"}])
json.dump({"tasks": At.merge(log_tab, on="task", how="left").to_dict("records"), "wall": summ.to_dict("records"),
           "rho_orig_excl": rho, "median_delta": d_med}, open(f"{OUT}/{STEM}.numbers.json", "w"), indent=1, default=str)
