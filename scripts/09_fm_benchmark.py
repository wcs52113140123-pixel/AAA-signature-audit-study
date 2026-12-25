"""09_fm_benchmark.py — H5: does Geneformer in-silico deletion prioritise genetically supported AAA genes
better than differential expression or expression level alone?

Gene universe: genes perturbed by ISP (publication harmonized) that also have a MAGMA result.
Gold standards (from gene_genetic_support.csv): strict, intermediate+strict, any tier (loose+).
Rankers (higher = more prioritised):
  ISP_abs        |shift toward goal|            ISP_signed   shift toward goal (deletion -> control-like)
  ISP_neglog10p  -log10 goal-vs-random p        DE_abs       |Wilcoxon score| (cell level, AAA vs ascending ctrl SMC)
  DE_up          Wilcoxon score (up in AAA)     PB_abs       |limma-voom t| (pseudobulk; untested genes = 0)
  Detection      N_Detections in ISP (expression-level baseline)   Mean_expr   mean log-normalised SMC expression
Metrics: AUROC, AUPRC / prevalence, hits in top 100 / 500; permutation p (2,000 random rankings) and
detection-stratified permutation (2,000 shuffles within 10 detection deciles) to test value beyond expression level.
"""
import numpy as np, pandas as pd, scanpy as sc
from sklearn.metrics import roc_auc_score, average_precision_score
B = (__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ ''); S = f"{B}/processed/scfm/"; G = f"{B}/processed/genetics/"
rng = np.random.default_rng(20261205); NP = 10000
isp = pd.read_csv(S + "isp_stats/smc_delete_goal_shift.csv").drop_duplicates("Gene_name").set_index("Gene_name")
gs = pd.read_csv(G + "gene_genetic_support.csv", low_memory=False).drop_duplicates("symbol").set_index("symbol")
gs = gs[gs.magma_z_aaagen.notna()]
w = pd.read_csv(S + "smc_de_cell_wilcoxon_AAA_vs_ascCtrl.csv").drop_duplicates("names").set_index("names")
pbk = pd.read_csv(S + "smc_de_pseudobulk_limma_AAA_vs_ascCtrl.csv").set_index("gene")
a = sc.read_h5ad(S + "smc_counts_for_geneformer.h5ad"); a = a[a.obs.state == "AAA"].copy()
sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a); mexp = pd.Series(np.asarray(a.X.mean(0)).ravel(), index=a.var_names)
U = isp.index.intersection(gs.index); df = pd.DataFrame(index=U)
df["ISP_abs"] = isp.loc[U, "Shift_to_goal_end"].abs(); df["ISP_signed"] = isp.loc[U, "Shift_to_goal_end"]
df["ISP_neglog10p"] = -np.log10(isp.loc[U, "Goal_end_vs_random_pval"].clip(lower=1e-300))
df["DE_abs"] = w.scores.reindex(U).abs().fillna(0); df["DE_up"] = w.scores.reindex(U).fillna(0)
df["PB_abs"] = pbk.t.reindex(U).abs().fillna(0); df["Detection"] = isp.loc[U, "N_Detections"]; df["Mean_expr"] = mexp.reindex(U).fillna(0)
tiers = {"strict": gs.loc[U, "support_tier"].eq("strict"), "intermediate_or_strict": gs.loc[U, "support_tier"].isin(["intermediate", "strict"]),
         "any_tier": gs.loc[U, "support_tier"].isin(["loose", "intermediate", "strict"])}
dec = pd.qcut(df.Detection.rank(method="first"), 10, labels=False).values
def metrics(score, y):
    o = np.argsort(-score); return dict(auroc=roc_auc_score(y, score), auprc_ratio=average_precision_score(y, score) / y.mean(),
                                       top100=int(y[o[:100]].sum()), top500=int(y[o[:500]].sum()))
rows = []
for tn, yb in tiers.items():
    y = yb.values.astype(int)
    if y.sum() < 3: continue
    # null distributions: fully random rankings, and rankings shuffled within detection deciles
    null_r = np.array([roc_auc_score(y, rng.random(len(y))) for _ in range(2000)])
    for rk in df.columns:
        s = df[rk].values.astype(float) + rng.random(len(df)) * 1e-12
        m = metrics(s, y)
        strat = np.empty(NP // 5)
        for i in range(len(strat)):
            s2 = s.copy()
            for d in range(10):
                ix = np.where(dec == d)[0]; s2[ix] = s[rng.permutation(ix)]
            strat[i] = roc_auc_score(y, s2)
        rows.append(dict(gold=tn, n_pos=int(y.sum()), n_universe=len(y), ranker=rk, **m,
                         p_vs_random=(1 + (null_r >= m["auroc"]).sum()) / (len(null_r) + 1),
                         p_beyond_detection=(1 + (strat >= m["auroc"]).sum()) / (len(strat) + 1)))
res = pd.DataFrame(rows); res.to_csv(G + "h5_fm_benchmark.csv", index=False)
pd.set_option("display.width", 200); print(res.round(4).to_string(index=False))
