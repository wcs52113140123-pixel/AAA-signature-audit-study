# 10_genetic_set_audit.R — run genetics-anchored gene sets through the same LOCO / matched-null audit
# used for published signatures (H4 follow-up): do causal-anchored genes discriminate AAA from control,
# and do they add information beyond cell composition?
suppressPackageStartupMessages({ library(data.table) })
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
G <- file.path(P, "genetics"); A <- file.path(P, "audit")
gs <- fread(file.path(G, "gene_genetic_support.csv"))[!is.na(magma_z_aaagen)]
coh <- load_primary()
sets <- list(strict = gs[support_tier == "strict", symbol],
             intermediate_or_strict = gs[support_tier %in% c("intermediate", "strict"), symbol],
             any_tier = gs[support_tier %in% c("loose", "intermediate", "strict"), symbol],
             magma_bonf_aaagen = gs[as.character(magma_bonf_aaagen) %in% c("TRUE", "True"), symbol])   # column is a Bonferroni-significance flag
stopifnot(length(sets$magma_bonf_aaagen) < 1000)
res <- rbindlist(lapply(names(sets), function(k) { g <- unique(sets[[k]]); r <- audit_signature(k, g, coh, discovery = character(0), B = 1000, seed = 11)
  cbind(set = k, n_genes = length(g), r) }), fill = TRUE)
fwrite(res, file.path(G, "h4_genetic_set_loco.csv"))
inf <- c("GSE57691", "GSE232911")
print(res[heldout %in% inf, .(set, n_genes, heldout, auc = round(auc, 3), null_median = round(null_median, 3), null_q95 = round(null_q95, 3), pct_vs_null = round(pct_vs_null, 3))])
