"""08_genetic_anchoring.py — H4: are published AAA signature genes enriched for human genetic support?

Inputs : processed/genetics/gene_genetic_support.csv (MAGMA AAAgen/FinnGen + coloc eQTL/pQTL; tiers)
         meta/signature_genes_long.csv, processed/audit/per_signature_primary_summary.csv
Tests  : (1) union of signature genes vs SNP-count-matched random genes (MAGMA z, any-tier support), B=10,000
         (2) per-signature support fraction: replicating vs non-replicating signatures
         (3) genes recurring across papers (>=3 signatures) vs single-paper genes
Output : processed/genetics/h4_signature_enrichment.csv, h4_per_signature.csv, h4_summary.txt
"""
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact
B = (__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ ''); G = f"{B}/processed/genetics/"
rng = np.random.default_rng(20261205); NB = 10000
gs = pd.read_csv(G + "gene_genetic_support.csv", low_memory=False).drop_duplicates("symbol").set_index("symbol")
gs = gs[gs.magma_z_aaagen.notna()]
gs["any_support"] = gs.support_tier.isin(["loose", "intermediate", "strict"])
gs["strict_or_int"] = gs.support_tier.isin(["intermediate", "strict"])
gs["nsnp_bin"] = pd.qcut(np.log10(gs.magma_nsnps_aaagen + 1), 20, labels=False, duplicates="drop")
gl = pd.read_csv(f"{B}/meta/signature_genes_long.csv")
gl = gl[(gl.stage == "final") & gl.hgnc_symbol.notna() & (gl.hgnc_symbol != "") & (gl.hgnc_mapping != "ambiguous_alias")]
ps = pd.read_csv(f"{B}/processed/audit/per_signature_primary_summary.csv")
ps["replicates"] = ps.replicates.astype(str).str.upper().eq("TRUE")
gl = gl[gl.pmid.isin(ps.pmid)]
freq = gl.drop_duplicates(["pmid", "hgnc_symbol"]).hgnc_symbol.value_counts()
sig_genes = [g for g in freq.index if g in gs.index]
out = []; log = []
def matched_null(genes, stat):
    bins = gs.loc[genes, "nsnp_bin"].values; pools = {b: gs.index[gs.nsnp_bin == b].values for b in np.unique(bins)}
    obs = stat(gs.loc[genes]); null = np.empty(NB)
    for i in range(NB):
        rg = [rng.choice(pools[b]) for b in bins]; null[i] = stat(gs.loc[rg])
    return obs, null, (1 + (null >= obs).sum()) / (NB + 1)
stats = {"mean_magma_z_aaagen": lambda d: d.magma_z_aaagen.mean(),
         "frac_any_support": lambda d: d.any_support.mean(),
         "frac_intermediate_or_strict": lambda d: d.strict_or_int.mean(),
         "n_strict": lambda d: (d.support_tier == "strict").sum()}
sets = {"all_signature_genes": sig_genes,
        "recurrent_ge3_papers": [g for g in sig_genes if freq[g] >= 3],
        "replicating_signatures": sorted(set(gl[gl.pmid.isin(ps.pmid[ps.replicates])].hgnc_symbol) & set(gs.index)),
        "nonreplicating_signatures": sorted(set(gl[gl.pmid.isin(ps.pmid[~ps.replicates])].hgnc_symbol) & set(gs.index))}
for sname, genes in sets.items():
    for k, f in stats.items():
        o, n, p = matched_null(genes, f)
        out.append(dict(gene_set=sname, n_genes=len(genes), statistic=k, observed=o, null_mean=n.mean(), null_q95=np.quantile(n, .95), enrichment=o / n.mean() if n.mean() else np.nan, p_upper=p))
res = pd.DataFrame(out); res.to_csv(G + "h4_signature_enrichment.csv", index=False)
log.append(res.round(4).to_string())
# per-signature support fraction
per = gl.drop_duplicates(["pmid", "hgnc_symbol"]).merge(gs[["any_support", "magma_z_aaagen", "support_tier"]], left_on="hgnc_symbol", right_index=True, how="inner")
per = per.groupby("pmid").agg(n_genes=("hgnc_symbol", "size"), frac_any_support=("any_support", "mean"), mean_z=("magma_z_aaagen", "mean"),
                               n_strict=("support_tier", lambda s: (s == "strict").sum())).reset_index().merge(ps[["pmid", "replicates", "mean_pct", "validation_class"]], on="pmid")
per.to_csv(G + "h4_per_signature.csv", index=False)
a, b_ = per[per.replicates].frac_any_support, per[~per.replicates].frac_any_support
log.append(f"per-signature support fraction: replicating median {a.median():.3f} (n={len(a)}) vs non-replicating {b_.median():.3f} (n={len(b_)}); MWU p={mannwhitneyu(a, b_).pvalue:.3g}")
log.append(f"signatures with >=1 strict gene: {(per.n_strict > 0).sum()}/{len(per)}; with >=1 any-tier gene: {(per.frac_any_support > 0).sum()}/{len(per)}")
from scipy.stats import spearmanr
r = spearmanr(per.frac_any_support, per.mean_pct); log.append(f"Spearman(support fraction, mean null percentile) rho={r.statistic:.3f} p={r.pvalue:.3g}")
strict = gs.index[gs.support_tier == "strict"].tolist()
log.append(f"strict-tier genes ({len(strict)}): {', '.join(strict)}; appearing in any signature: {sorted(set(strict) & set(sig_genes))}")
top = freq.head(20); log.append("top recurrent signature genes and tier: " + "; ".join(f"{g}({top[g]},{gs.support_tier.get(g, 'NA')})" for g in top.index))
open(G + "h4_summary.txt", "w").write("\n".join(log)); print("\n".join(log))
