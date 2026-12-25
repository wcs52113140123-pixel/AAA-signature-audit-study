"""Fig. 1 (publication) — Results-first overview. publication look, publication de-clutter.
Layout (180 x H mm):
  row 1  a papers per year (stacked bar) | b sigcalib framework ring (only schematic; one result per step) | c signature size (unit chart)
  row 2  d corpus flow (Sankey, full width)
  row 3  e HERO: cohort informativeness table-plot (simulated informativeness curve over a log samples-per-group
         dumbbell; null q95; share of AUCs with an unbeatable null; papers using each cohort)
All numbers are read from data files. Run from the workspace root: python scripts/figures_170mm/fig1.py
"""
import re, sys, os, json
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from plot_common import *
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge, Circle, FancyArrowPatch, Rectangle
from matplotlib.colors import LinearSegmentedColormap

setup()
STEM = "fig1_overview_publication"
INK, AX = SEM["ink"], SEM["axis"]

# ------------------------------------------------------------------ data
atlas = pd.read_csv(f"{ROOT}/meta/signature_atlas_full.csv", low_memory=False)
el = atlas[atlas.eligible.astype(str).str.lower() == "yes"].copy()
n_records = len(atlas); n_papers = len(el)
ps = pd.read_csv(f"{ROOT}/processed/audit/per_signature_primary_summary.csv")
n_eval = len(ps); n_rep = int(ps.replicates.sum())
loco = pd.read_csv(f"{ROOT}/processed/audit/audit_primary_loco.csv")
n_auc = int(loco.auc.notna().sum())
inf = pd.read_csv(f"{ROOT}/processed/audit/cohort_null_informativeness.csv")
gsz = pd.read_csv(f"{ROOT}/processed/figure_inputs/source_data/prep/loco_cohort_group_sizes.csv")
analysis01 = pd.read_csv(f"{ROOT}/processed/audit/phase2/analysis01_replication_vs_null_corpora.csv")
analysis01A = analysis01[(analysis01.null_variant == "A")].set_index("criterion")
sim = pd.read_csv(f"{ROOT}/processed/audit/phase2/analysis14_simulation_summary.csv")
nr = sim[sim.scenario == "null_random"]
fpr = (nr.rate_exceed * nr.reps).sum() / nr.reps.sum(); n_null_reps = int(nr.reps.sum()); n_sim = int(sim.reps.sum())
k5 = pd.read_csv(f"{ROOT}/processed/genetics/phase2/analysis05_compartment_locus_exprmatched.csv")
k5r = k5[(k5.reference == "integrated_atlas") & (~k5.cpm_filter_ge1) & (k5.gene_set == "intermediate+strict") & (k5.exclusion == "none")].iloc[0]
flow = pd.read_csv(f"{ROOT}/meta/corpus_flow.csv").set_index("step")
search_date = re.search(r"(\d{4}-\d{2}-\d{2})", flow.loc["Q2_PubMed_signature_query", "note"]).group(1)
assert int(flow.loc["Union_records", "n"]) == n_records and int(flow.loc["Eligible_total", "n"]) == n_papers

# b: papers per year x validation class
vc_map = {"no_dataset_validation": "No dataset validation", "internal_only": "Internal only",
          "external_public_dataset": "External public dataset"}
yr = pd.crosstab(el.year, el.validation_class).reindex(columns=list(vc_map)).fillna(0).astype(int)
yr = yr.reindex(range(int(el.year.min()), int(el.year.max()) + 1), fill_value=0)
srcb = yr.rename(columns=vc_map).reset_index().rename(columns={"index": "year"}); srcb["total"] = yr.sum(1).values
write_src(srcb, "fig1a_papers_per_year")

# c: cohort design
def gse(s): return set(re.findall(r"GSE\d+", str(s)))
use = {}
for _, r in el.iterrows():
    for g in gse(r.training_datasets) | gse(r.validation_datasets): use[g] = use.get(g, 0) + 1
props = pd.read_csv(f"{ROOT}/processed/audit/deconv_bayesprism_props.csv")
g47 = props[props.cohort == "GSE47472"].group.value_counts()
cdes = gsz.merge(inf, left_on="cohort", right_on="heldout")[["cohort", "n_case", "n_ctrl", "null_q95_median"]]
cdes = pd.concat([cdes, pd.DataFrame([{"cohort": "GSE47472", "n_case": int(g47.get("AAA_neck")), "n_ctrl": int(g47.get("Control")),
                                       "null_q95_median": np.nan}])], ignore_index=True)
cdes["papers_using"] = cdes.cohort.map(lambda g: use.get(g, 0))
cdes["informative"] = cdes.null_q95_median.round(3) < 0.999
cdes["status"] = np.where(cdes.cohort == "GSE47472", "excluded: probe-value misalignment",
                          np.where(cdes.informative, "informative", "uninformative (null q95 = 1.0)"))
cdes["min_per_group"] = cdes[["n_case", "n_ctrl"]].min(1)
cdes = cdes.sort_values(["informative", "min_per_group"], ascending=[False, False]).reset_index(drop=True)
cdes = pd.concat([cdes[cdes.cohort != "GSE47472"], cdes[cdes.cohort == "GSE47472"]], ignore_index=True)
inf_n = (nr[nr.ratio == 1].assign(w=lambda d: d.frac_informative * d.reps).groupby("n_ctrl")[["w", "reps"]].sum())
inf_n = (inf_n.w / inf_n.reps).rename("frac_informative_1to1").reset_index()
write_src(cdes, "fig1e_cohort_design"); write_src(inf_n, "fig1e_simulated_informativeness_by_n")
thr_lo = int(inf_n[inf_n.frac_informative_1to1 >= 0.95].n_ctrl.min())
n_inf_coh = int(cdes.informative.sum()); n_coh = int(cdes.null_q95_median.notna().sum())

# d: signature size classes
sizes = el[["pmid", "n_genes"]].copy()
bins = [(1, 1, "1"), (2, 2, "2"), (3, 3, "3"), (4, 4, "4"), (5, 6, "5–6"), (7, 10, "7–10"), (11, 10**6, ">10")]
dd = pd.DataFrame([{"class": lab, "lo": lo, "hi": hi, "n_signatures": int(sizes.n_genes.between(lo, hi).sum())} for lo, hi, lab in bins])
assert dd.n_signatures.sum() == len(sizes)
write_src(sizes, "fig1c_signature_size"); write_src(dd, "fig1c_signature_size_classes")
med = float(np.median(sizes.n_genes)); n_le10 = int((sizes.n_genes <= 10).sum())

# e: corpus flow
atlas["fulltext"] = ~atlas.text_source.eq("abstract_only")
atlas["elig"] = atlas.eligible.astype(str).str.lower().eq("yes")
e2 = el.merge(ps[["sig_id", "replicates"]], left_on="pmid", right_on="sig_id", how="left")
e2["evaluable"] = e2.sig_id.notna()
n_full = int(atlas.fulltext.sum()); assert n_full == int(flow.loc["Fulltext_PMC_XML_obtained", "n"]) + int(flow.loc["Fulltext_OA_PDF_other_source", "n"])
ct_te = pd.crosstab(atlas.fulltext, atlas.elig)
ct_ve = pd.crosstab(e2.validation_class, e2.evaluable)
ct_vr = pd.crosstab(e2[e2.evaluable].validation_class, e2[e2.evaluable].replicates.astype(bool))
rows = []
for ft in (True, False):
    rows.append({"from": "Records", "to": "Full text" if ft else "Abstract only", "n": int(atlas.fulltext.eq(ft).sum())})
    for el_ in (True, False):
        rows.append({"from": "Full text" if ft else "Abstract only", "to": "Eligible" if el_ else "Not eligible", "n": int(ct_te.loc[ft, el_])})
for v in vc_map:
    rows.append({"from": "Eligible", "to": vc_map[v], "n": int((el.validation_class == v).sum())})
    for ev in (True, False):
        rows.append({"from": vc_map[v], "to": "Evaluable" if ev else "Not evaluable", "n": int(ct_ve.loc[v].get(ev, 0)),
                     "class": vc_map[v]})
    for rp in (True, False):
        rows.append({"from": "Evaluable", "to": "Replicating" if rp else "Not replicating", "n": int(ct_vr.loc[v].get(rp, 0)),
                     "class": vc_map[v]})
FL = pd.DataFrame(rows); write_src(FL, "fig1d_corpus_flow_links")
assert FL[FL["from"] == "Records"].n.sum() == n_records
assert FL[(FL["to"] == "Eligible")].n.sum() == n_papers
assert FL[(FL["to"] == "Evaluable")].n.sum() == n_eval and FL[(FL["to"] == "Replicating")].n.sum() == n_rep


unb = loco.dropna(subset=["auc","null_q95"]).groupby("heldout").null_q95.apply(lambda x:(x>=1).mean())
cdes["pct_unbeatable_null"] = cdes.cohort.map(lambda c_: 100 * unb.get(c_, np.nan))
write_src(cdes, "fig1e_cohort_design")

# ------------------------------------------------------------------ figure
H = 170
G = Grid(height_mm=H)
fig = G.fig
T1, T2, T3 = 1.0, 67.0, 102.0
cols_b = {"No dataset validation": "#DADADA", "Internal only": "#9A9A9A", "External public dataset": "#3B3B3B"}
vlab = {"External public dataset": "external", "Internal only": "internal only", "No dataset validation": "none"}

# ================= a: papers per year (stacked bar) =================
G.slot("a", 2.0, T1, 49.0, 65.0, title="Corpus grew from 2021")
axa = G.ax("a", 9.0, T1 + 6.0, 41.5, 49.0); axa.set_label("a_bar")
years = np.array(yr.index, dtype=int)
bottom = np.zeros(len(years))
for c, lab in vc_map.items():
    v = yr[c].values.astype(float)
    axa.bar(years, v, bottom=bottom, width=0.72, color=cols_b[lab], lw=0, zorder=3)
    bottom += v
tot = yr.sum(1).values
for x_, tv in zip(years, tot):
    if tv > 0: axa.text(x_, tv + 0.4, str(int(tv)), ha="center", va="bottom", fontsize=5, color=INK)
axa.set_xlim(years.min() - 0.7, years.max() + 0.7); axa.set_ylim(0, tot.max() * 1.15)
axa.set_xticks([y for y in years if y % 2 == 0]); axa.set_xticklabels([f"’{str(y)[2:]}" for y in years if y % 2 == 0])
axa.set_yticks([0, 10, 20]); axa.set_ylabel("Papers", labelpad=1)
# in-axes key (validation design of the source paper; shared with d)
ky = tot.max() * 1.08
axa.text(years.min() - 0.3, ky, "validation", fontsize=5, color=AX, va="center")
for j, lab in enumerate(["External public dataset", "Internal only", "No dataset validation"]):
    yy = ky - (j + 1) * tot.max() * 0.075
    axa.add_patch(Rectangle((years.min() - 0.3, yy - 0.55), 0.8, 1.1, fc=cols_b[lab], ec="none", zorder=4))
    axa.text(years.min() + 0.75, yy, vlab[lab], fontsize=5, va="center", color=INK)
NUM_A = {"papers_by_year": dict(zip(map(int, years), map(int, tot)))}

# ================= b: framework ring (one result per step) =================
G.slot("b", 51.0, T1, 75.0, 65.0, title="sigcalib audit framework")
sa = G.ax("b", 51.0, T1 + 3.5, 74.0, 60.5)
sa.set_xlim(0, 64.0); sa.set_ylim(0, 50.0); sa.set_aspect("equal"); sa.axis("off"); sa.set_label("b_ring")
cx, cy = 32.0, 25.0
R_in, R_out, R_band = 8.4, 22.0, 24.2
steps = [
    ("Corpus", SEM["signature"], f"{n_papers} papers", False),
    ("Integrity QC", SEM["defect"], "defects flagged", True),
    ("Rescoring", "#003C67", f"{n_auc} AUCs", True),
    ("Matched nulls", SEM["null"], f"FPR {100*fpr:.1f}%", True),
    ("Replication", SEM["GSE232911"], f"{int(analysis01A.loc['lenient','observed'])} vs {analysis01A.loc['lenient','null_mean']:.1f}", True),
    ("Genetics", SEM["strict"], f"{100*k5r.frac_stromal:.0f}% vs {100*k5r.exprmatched_null_frac:.0f}%", False),
]
theta_c = [330, 30, 90, 150, 210, 270]; half = 28.0
def P(r, th):
    t = np.deg2rad(th); return cx + r * np.sin(t), cy + r * np.cos(t)
for i, ((title, col, res, pkg), th) in enumerate(zip(steps, theta_c)):
    a1, a2 = 90 - (th + half), 90 - (th - half)
    sa.add_patch(Wedge((cx, cy), R_out, a1, a2, width=R_out - R_in, fc=tint(col, 0.88), ec="none", lw=0, zorder=1))
    sa.add_patch(Wedge((cx, cy), R_band, a1, a2, width=R_band - R_out - 0.5, fc=col, ec="none", lw=0, zorder=2))
    th_arc = np.linspace(th - half, th + half, 60)
    xs, ys = P(R_in - 0.9, th_arc)
    sa.plot(xs, ys, color=SEM["signature"] if pkg else AX, lw=1.4 if pkg else 0.6,
            ls="-" if pkg else (0, (2.5, 1.5)), solid_capstyle="butt", zorder=3)
    tx, ty = P(15.4, th)
    if th not in (90, 270): tx = cx + (tx - cx) * 1.2
    sa.text(tx, ty + 0.4, title, ha="center", va="bottom", fontsize=5.5, fontweight="bold", color=INK, zorder=5)
    rc = shade(col, 0.15) if col != SEM["null"] else SEM["q95"]
    sa.text(tx, ty - 0.4, res, ha="center", va="top", fontsize=5.5, color=rc, zorder=5)
    bx, by = P(R_band + 2.4, th)
    sa.text(bx, by, str(i + 1), ha="center", va="center", fontsize=6, fontweight="bold", color=col if col != SEM["null"] else SEM["q95"], zorder=5)
    gth = th + 30
    x0_, y0_ = P(R_out - 1.5, gth - 2.6); x1_, y1_ = P(R_out - 1.5, gth + 2.6)
    if i < 5:
        sa.add_patch(FancyArrowPatch((x0_, y0_), (x1_, y1_), arrowstyle="-|>", mutation_scale=5.5, lw=0.8, color=INK,
                                     connectionstyle="arc3,rad=-0.15", zorder=6))
sa.add_patch(Circle((cx, cy), R_in - 2.0, fc="white", ec=SEM["signature"], lw=0.8, zorder=3))
sa.text(cx, cy + 0.9, "sigcalib", ha="center", va="center", fontsize=6, fontweight="bold", color=SEM["signature"], zorder=5)
sa.text(cx, cy - 2.0, "steps 2–5", ha="center", va="center", fontsize=5, color=INK, zorder=5)
# key: solid inner arc = sigcalib function, dashed = study-specific
sa.plot([12, 15], [-3.4, -3.4], color=SEM["signature"], lw=1.4, solid_capstyle="butt"); sa.text(15.8, -3.4, "R package", fontsize=5, va="center")
sa.plot([33, 36], [-3.4, -3.4], color=AX, lw=0.6, ls=(0, (2.5, 1.5))); sa.text(36.8, -3.4, "study-specific", fontsize=5, va="center")
sa.set_ylim(-5, 50.0)
for _, _, _, pkg in steps: pass

# ================= c: signature size (unit chart) =================
G.slot("c", 127.0, T1, 51.0, 62.0, title="Signatures are small")
axd = G.ax("c", 128.0, T1 + 6.0, 50.0, 49.0); axd.set_label("c_units")
UW = 2
med_class = dd[(dd.lo <= med) & (dd.hi >= med)]["class"].iloc[0]
for k, r in dd.iterrows():
    n_ = int(r.n_signatures)
    for u in range(n_):
        col_, row_ = u % UW, u // UW
        x_ = k * (UW + 0.6) + col_; y_ = row_
        fc_ = SEM["signature"] if r["class"] == med_class else SEM["nonrep"]
        axd.add_patch(Rectangle((x_ + 0.08, y_ + 0.08), 0.84, 0.84, fc=fc_, ec="none"))
    axd.text(k * (UW + 0.6) + UW / 2, -(n_ // -UW) + 0.3, str(n_), ha="center", va="bottom", fontsize=5, color=INK)
axd.set_xlim(-0.3, len(dd) * (UW + 0.6) - 0.5); axd.set_ylim(0, 12.9); axd.set_aspect("equal", anchor="S")
axd.set_xticks([k * (UW + 0.6) + UW / 2 for k in range(len(dd))]); axd.set_xticklabels(dd["class"].tolist(), fontsize=5.5)
axd.set_yticks([]); axd.spines["left"].set_visible(False); axd.tick_params(axis="x", length=0, pad=1.5)
axd.set_xlabel("Genes per signature", labelpad=1)
axd.text(-0.2, 12.85, f"median {med:g} · {n_le10}/{len(sizes)} ≤ 10", ha="left", va="top", fontsize=5.5, color=SEM["signature"], fontweight="bold")

# ================= d: Sankey corpus flow (full width) =================
EX, EW, EH = 2.0, 176.0, 33.0
G.slot("d", EX, T2, EW, EH, title=f"{n_records} records, {n_rep} replicating signatures")
axe = G.ax("d", EX + 12.0, T2 + 4.5, EW - 24.0, EH - 4.5); axe.set_label("d_sankey")
axe.set_xlim(0, 100); axe.set_ylim(0, 100); axe.axis("off")
cols_x = [0.5, 19, 38, 57, 76, 94]
NW = 1.0
scale = 90.0 / n_records
gapu = 3.2
vcol = {"External public dataset": cols_b["External public dataset"], "Internal only": cols_b["Internal only"],
        "No dataset validation": "#BDBDBD"}
ncount = lambda frm=None, to=None: int(FL[(FL["to"] == to)].n.sum()) if to else int(FL[FL["from"] == frm].n.sum())
nodes = [
    [("Records", n_records)],
    [("Full text", ncount(to="Full text")), ("Abstract only", ncount(to="Abstract only"))],
    [("Eligible", ncount(to="Eligible")), ("Not eligible", ncount(to="Not eligible"))],
    [(vc_map[v], ncount(to=vc_map[v])) for v in ["external_public_dataset", "internal_only", "no_dataset_validation"]],
    [("Evaluable", ncount(to="Evaluable")), ("Not evaluable", ncount(to="Not evaluable"))],
    [("Replicating", ncount(to="Replicating")), ("Not replicating", ncount(to="Not replicating"))],
]
pos = {}
for ci, col in enumerate(nodes):
    y = 97.0
    for name, n in col:
        h = n * scale; pos[name] = [cols_x[ci], y, y - h, y]; y -= h + gapu
node_col = {"Records": "#3B3B3B", "Full text": "#595959", "Abstract only": "#9E9E9E", "Eligible": SEM["signature"],
            "Not eligible": "#C8C8C8", "Evaluable": SEM["signature"], "Not evaluable": "#C8C8C8",
            "Replicating": SEM["signature"], "Not replicating": SEM["nonrep"], **vcol}
cin = {k: v[1] for k, v in pos.items()}
order_links = [("Records", "Full text"), ("Records", "Abstract only"), ("Full text", "Eligible"), ("Full text", "Not eligible"),
               ("Abstract only", "Eligible"), ("Abstract only", "Not eligible")]
for v in ["external_public_dataset", "internal_only", "no_dataset_validation"]:
    order_links.append(("Eligible", vc_map[v]))
for v in ["external_public_dataset", "internal_only", "no_dataset_validation"]:
    order_links += [(vc_map[v], "Evaluable"), (vc_map[v], "Not evaluable")]
for v in ["external_public_dataset", "internal_only", "no_dataset_validation"]:
    order_links += [("Evaluable", "Replicating", vc_map[v]), ("Evaluable", "Not replicating", vc_map[v])]
for lk in order_links:
    frm, to = lk[0], lk[1]
    sub = FL[(FL["from"] == frm) & (FL["to"] == to)]
    if len(lk) == 3: sub = sub[sub["class"] == lk[2]]
    n = int(sub.n.sum())
    if n == 0: continue
    h = n * scale
    xs0 = pos[frm][0] + NW; xs1 = pos[to][0]
    y0a = pos[frm][3]; y0b = y0a - h; pos[frm][3] = y0b
    y1a = cin[to]; y1b = y1a - h; cin[to] = y1b
    if len(lk) == 3: colr = vcol[lk[2]]
    elif frm in vcol: colr = vcol[frm]
    elif to in vcol: colr = vcol[to]
    else: colr = node_col[to] if to in ("Not eligible",) else "#9E9E9E"
    if to == "Eligible": colr = SEM["signature"]
    alpha = 0.55 if to != "Not eligible" else 0.35
    pp = ribbon(axe, xs0, xs1, y0a, y0b, y1a, y1b, fc=colr, ec="none", alpha=alpha, lw=0, zorder=1)
    if len(lk) == 3 and to == "Replicating":
        grad = np.linspace(0, 1, 64).reshape(1, -1)
        cm = LinearSegmentedColormap.from_list("g", [colr, SEM["signature"]])
        im = axe.imshow(grad, extent=[xs0, xs1, min(y0b, y1b) - 1, max(y0a, y1a) + 1], cmap=cm, aspect="auto", alpha=0.8, zorder=1.5)
        im.set_clip_path(pp); pp.set_alpha(0.0)
for name, (x, top, bot, _) in pos.items():
    axe.add_patch(Rectangle((x, bot), NW, top - bot, fc=node_col[name], ec="none", zorder=3))
short = {"External public dataset": "External", "No dataset validation": "None", "Internal only": "Internal",
         "Abstract only": "Abstract", "Not replicating": "Not replicating", "Not evaluable": "Not evaluable"}
for ci, col in enumerate(nodes):
    for name, n in col:
        x, top, bot, _ = pos[name]; ymid = (top + bot) / 2
        nm = short.get(name, name)
        if ci == 0:
            axe.text(x - 0.8, ymid, f"{name}\n{n}", ha="right", va="center", fontsize=5.5, color=INK, linespacing=1.2, fontweight="bold")
        elif ci == len(nodes) - 1:
            axe.text(x + NW + 0.6, ymid, f"{nm}\n{n}", ha="left", va="center", fontsize=5.5, linespacing=1.2,
                     color=SEM["signature"] if name == "Replicating" else INK, fontweight="bold" if name == "Replicating" else "normal")
        else:
            small = (top - bot) < 6
            axe.text(x + NW + 0.6, (bot - 0.4) if small else ymid, f"{nm} {n}", ha="left", va="top" if small else "center",
                     fontsize=5.5 if not small else 5, color=INK, zorder=5, fontweight="bold" if name in ("Eligible", "Evaluable") else "normal")

# ================= e: HERO — cohort informativeness table-plot =================
G.slot("e", 2.0, T3, 176.0, H - T3 - 1.0, title=f"Only {n_inf_coh} of {n_coh} held-out cohorts are informative")
ET = T3 + 6.0          # top of curve strip
CH = 17.0              # curve strip height
RT = ET + CH + 4.0     # top of row block
RH = H - RT - 9.0      # row block height
XL, XW = 24.0, 74.0    # dumbbell axis
rowsE = cdes.reset_index(drop=True)
nR = len(rowsE); yrow = np.arange(nR)[::-1].astype(float)
def ccol(c):
    return SEM[c] if c in ("GSE57691", "GSE232911") else (SEM["defect"] if c == "GSE47472" else AX)
XLIM = (2.6, 110)
# curve strip
axs = G.ax("e", XL, ET, XW, CH); axs.set_label("e_curve")
axs.plot(inf_n.n_ctrl, 100 * inf_n.frac_informative_1to1, color=SEM["signature"], lw=1.2, marker="o", ms=2.4, mfc="white", mec=SEM["signature"], mew=0.7, zorder=3)
axs.axhline(95, color=SEM["q95"], lw=0.5, ls=(0, (3, 1.5)))
axs.set_xscale("log"); axs.set_xlim(*XLIM); axs.minorticks_off(); axs.set_xticks([])
axs.set_ylim(0, 105); axs.set_yticks([0, 50, 100]); axs.set_ylabel("Simulated\ninformative (%)", fontsize=5.5, labelpad=1, linespacing=1.2)
axs.spines["bottom"].set_visible(False)
axs.text(XLIM[1] * 0.93, 92, "95%", ha="right", va="top", fontsize=5, color=SEM["q95"])
# dumbbell block
axr = G.ax("e", XL, RT, XW, RH); axr.set_label("e_dumbbell")
for y_, (_, r) in zip(yrow, rowsE.iterrows()):
    c = ccol(r.cohort); inf_ = bool(r.informative)
    if not inf_ or r.cohort == "GSE47472":
        axr.axhspan(y_ - 0.5, y_ + 0.5, color=tint(SEM["null_band"], 0.35) if r.cohort != "GSE47472" else tint(SEM["defect"], 0.88), lw=0, zorder=0)
    lo_, hi_ = sorted([r.n_ctrl, r.n_case])
    axr.plot([lo_, hi_], [y_, y_], color=c, lw=1.6 if inf_ else 1.0, zorder=2, solid_capstyle="round")
    if r.n_ctrl == r.n_case:
        axr.plot(r.n_case, y_, "o", ms=4.0, fillstyle="left", mfc=c, mfcalt="white", mec=c, mew=1.0, zorder=3)
    else:
        axr.plot(r.n_ctrl, y_, "o", ms=4.6 if inf_ else 3.6, mfc="white", mec=c, mew=1.0, zorder=3)
        axr.plot(r.n_case, y_, "o", ms=4.6 if inf_ else 3.6, mfc=c, mec=c, mew=0.6, zorder=3)
for a_ in (axs, axr):
    a_.axvspan(XLIM[0], thr_lo, color=SEM["null_band"], alpha=0.45, lw=0, zorder=0)
    a_.axvline(thr_lo, color=SEM["q95"], lw=0.6, ls=(0, (3, 1.5)), zorder=1)
axs.text(thr_lo * 1.06, 40, f"≥{thr_lo}/group", ha="left", va="center", fontsize=5.5, color=INK, fontweight="bold")
axr.set_xscale("log"); axr.set_xlim(*XLIM); axr.minorticks_off()
axr.set_xticks([3, 5, 10, 20, 50, 100]); axr.set_xticklabels(["3", "5", "10", "20", "50", "100"])
axr.set_ylim(-0.5, nR - 0.5); axr.set_yticks(yrow)
axr.set_yticklabels(rowsE.cohort.tolist(), fontsize=6)
for t, (_, r) in zip(axr.get_yticklabels(), rowsE.iterrows()):
    t.set_color(ccol(r.cohort) if ccol(r.cohort) != AX else INK)
    if bool(r.informative): t.set_fontweight("bold")
axr.tick_params(axis="y", length=0, pad=2)
axr.set_xlabel("Samples per group (log)", labelpad=1)
# AAA / control key inside dumbbell axis (upper right, informative rows have room)
axk = G.ax("e", 103.0, ET + 0.0, 75.0, 13.0); axk.axis("off"); axk.set_xlim(0, 75); axk.set_ylim(0, 12); axk.set_label("e_key")
axk.plot(1.5, 10.5, "o", ms=3.6, mfc=AX, mec=AX); axk.text(3.5, 10.5, "AAA", fontsize=5.5, va="center")
axk.plot(14.5, 10.5, "o", ms=3.6, mfc="white", mec=AX, mew=1.0); axk.text(16.5, 10.5, "control", fontsize=5.5, va="center")
axk.plot(31.5, 10.5, "o", ms=3.6, fillstyle="left", mfc=AX, mfcalt="white", mec=AX, mew=1.0); axk.text(33.5, 10.5, "equal n", fontsize=5.5, va="center")
axk.add_patch(Rectangle((0.2, 5.4), 2.6, 2.2, fc=SEM["null_band"], alpha=0.45, ec="none")); axk.text(3.5, 6.5, f"below {thr_lo} per group (simulated informative < 95%)", fontsize=5.5, va="center")
axk.add_patch(Rectangle((0.2, 1.4), 2.6, 2.2, fc=tint(SEM["null_band"], 0.35), ec="none")); axk.text(3.5, 2.5, "uninformative: null q95 = 1", fontsize=5.5, va="center")
axk.add_patch(Rectangle((40.2, 1.4), 2.6, 2.2, fc=tint(SEM["defect"], 0.88), ec="none")); axk.text(43.5, 2.5, "excluded", fontsize=5.5, va="center")
# column helpers
def col_axis(x, w, label):
    a_ = G.ax("e", x, RT, w, RH); a_.set_ylim(-0.5, nR - 0.5); a_.set_yticks([])
    a_.spines["left"].set_visible(False)
    for y_, (_, r) in zip(yrow, rowsE.iterrows()):
        if not bool(r.informative) or r.cohort == "GSE47472":
            a_.axhspan(y_ - 0.5, y_ + 0.5, color=tint(SEM["null_band"], 0.35) if r.cohort != "GSE47472" else tint(SEM["defect"], 0.88), lw=0, zorder=0)
    a_.set_title(label, fontsize=6, pad=3, loc="left", color=INK)
    return a_
# null q95
aq = col_axis(103.0, 26.0, "Null q95"); aq.set_label("e_q95")
for y_, (_, r) in zip(yrow, rowsE.iterrows()):
    if r.cohort == "GSE47472":
        aq.text(0.75, y_, "excluded", ha="center", va="center", fontsize=5.5, color=SEM["defect"], fontweight="bold"); continue
    q = float(r.null_q95_median); c = ccol(r.cohort)
    aq.barh(y_, q - 0.5, left=0.5, height=0.62, color=tint(c, 0.4) if c != AX else "#9E9E9E", lw=0, zorder=2)
    aq.text(q - 0.01 if q >= 0.99 else q - 0.01, y_, f"{q:.2f}", ha="right", va="center", fontsize=5.5,
            color="white" if q >= 0.99 else INK, fontweight="bold", zorder=3)
aq.axvline(1.0, color=SEM["q95"], lw=0.5, ls=(0, (3, 1.5)))
aq.set_xlim(0.5, 1.0); aq.set_xticks([0.5, 0.75, 1.0]); aq.set_xticklabels(["0.5", "0.75", "1"]); aq.set_xlabel("AUC", labelpad=1)
# unbeatable null share
au = col_axis(133.0, 22.0, "Null unbeatable"); au.set_label("e_unbeat")
for y_, (_, r) in zip(yrow, rowsE.iterrows()):
    if r.cohort == "GSE47472": continue
    u = float(r.pct_unbeatable_null); c = ccol(r.cohort)
    au.barh(y_, u, height=0.62, color=tint(c, 0.4) if c != AX else "#9E9E9E", lw=0, zorder=2)
    au.text(u + 2 if u < 70 else u - 2, y_, f"{u:.0f}%", ha="left" if u < 70 else "right", va="center", fontsize=5.5,
            color=INK if u < 70 else "white", fontweight="bold", zorder=3)
au.set_xlim(0, 100); au.set_xticks([0, 50, 100]); au.set_xlabel("% of AUCs", labelpad=1)
# papers using
ap_ = col_axis(159.0, 19.0, "Papers using"); ap_.set_label("e_papers")
for y_, (_, r) in zip(yrow, rowsE.iterrows()):
    c = ccol(r.cohort); pu = int(r.papers_using)
    ap_.barh(y_, pu, height=0.62, color=c if c != AX else "#9E9E9E", alpha=0.85, lw=0, zorder=2)
    ap_.text(pu + 1.5, y_, str(pu), ha="left", va="center", fontsize=5.5, color=INK, zorder=3)
ap_.set_xlim(0, pmax_ := float(rowsE.papers_using.max()) * 1.35); ap_.set_xticks([0, 50]); ap_.set_xlabel("papers", labelpad=1)

paths = save(G, STEM)
rep = run_audits(G, STEM, rows=[["a", "b", "c"]], cols=[["a", "d", "e"]],
                 align_axes=[axr, aq, au, ap_], align_ids=["e1", "e2", "e3", "e4"], align_row_groups=[["e1", "e2", "e3", "e4"]],
                 exemptions=[{"panels": ["e1", "e2", "e3", "e4"], "checks": ["horizontal-gutter", "panel-width"],
                              "reason": "table-plot columns of different widths share rows by design"}])
with open(f"{OUT}/{STEM}.layout.json","w") as out_file:
    json.dump(rep,out_file,indent=2,default=lambda x:x.item() if isinstance(x,np.generic) else str(x))
print(json.dumps({k: (v.get("pass") if isinstance(v, dict) else v) for k, v in rep.items()}))
json.dump({"n_records": n_records, "n_fulltext": n_full, "n_papers": n_papers, "n_eval": n_eval, "n_rep": n_rep, "n_auc": n_auc,
           "fpr": fpr, "n_null_reps": n_null_reps, "n_sim": n_sim, "thr_lo": thr_lo, "search_date": search_date,
           "median_size": med, "n_le10": n_le10, "size_classes": dd.to_dict("records"), "flow_links": FL.to_dict("records"),
           "lenient_obs": int(analysis01A.loc["lenient", "observed"]), "lenient_null_mean": float(analysis01A.loc["lenient", "null_mean"]),
           "stromal_frac": float(k5r.frac_stromal), "stromal_null": float(k5r.exprmatched_null_frac),
           "n_inf_coh": n_inf_coh, "n_coh": n_coh, **NUM_A, "sim_informative_by_n": inf_n.to_dict("records"),
           "cohort_design": cdes[["cohort", "n_case", "n_ctrl", "null_q95_median", "pct_unbeatable_null", "papers_using", "status"]].astype(object).where(pd.notna(cdes), None).to_dict("records")},
          open(f"{OUT}/{STEM}.numbers.json", "w"), indent=1, default=str)
