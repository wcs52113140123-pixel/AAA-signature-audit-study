# 14_adjusted_de_genetics.R — does composition-adjusted differential expression recover genetically supported
# AAA genes better than standard (unadjusted) DE? Two informative cohorts; NNLS and BayesPrism covariates.
suppressPackageStartupMessages({ library(data.table); library(limma) })
setwd(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"")); source("scripts/03_audit_engine.R")
gs <- fread("processed/genetics/gene_genetic_support.csv")[!is.na(magma_z_aaagen)]
gold <- list(strict = gs[support_tier == "strict", symbol], inter_strict = gs[support_tier %in% c("intermediate", "strict"), symbol],
             any_tier = gs[support_tier %in% c("loose", "intermediate", "strict"), symbol])
props <- list(nnls = fread("processed/deconv_nnls_props.csv"), bayesprism = fread("processed/audit/deconv_bayesprism_props.csv"))
for (m in names(props)) if (!"immune" %in% names(props[[m]])) props[[m]][, immune := Macrophage_Mono + T + B + Plasma + NK + DC + Neutrophil + Mast]
get_cohort <- function(k) { s <- readRDS(file.path(P, paste0(k, ".rds"))); X <- harmonize_symbols(s$expr); X <- X[!is.na(rownames(X)), ]; ph <- as.data.table(s$pheno)
  if (k == "GSE57691") { keep <- ph$group %in% c("AAA", "Control"); X <- X[, keep]; ph <- ph[keep]; ph[, id := sample] }
  else { ph[, id := patient] }   # GSE232911: average per individual
  list(X = X, ph = ph) }
auc_rank <- function(score, isgold) { r <- rank(score); n1 <- sum(isgold); n0 <- sum(!isgold); (sum(r[isgold]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
res <- list(); tts <- list()
for (k in c("GSE57691", "GSE232911")) {
  co <- get_cohort(k)
  for (m in names(props)) {
    pr <- props[[m]][cohort == k]; ph <- merge(co$ph, pr[, .(sample, SMC, immune, Fibroblast, Endothelial)], by = "sample")
    X <- co$X[, ph$sample]
    if (k == "GSE232911") { idx <- split(seq_len(nrow(ph)), ph$id); X <- sapply(idx, function(ix) rowMeans(X[, ix, drop = FALSE]))
      ph <- ph[, .(group = group[1], SMC = mean(SMC), immune = mean(immune), Fibroblast = mean(Fibroblast), Endothelial = mean(Endothelial)), by = id][match(colnames(X), id)] }
    X <- X[apply(X, 1, var) > 0, ]; y <- as.integer(ph$group == "AAA")
    designs <- list(unadjusted = model.matrix(~ y), adj_SMC_immune = model.matrix(~ y + ph$SMC + ph$immune),
                    adj_4types = model.matrix(~ y + ph$SMC + ph$immune + ph$Fibroblast + ph$Endothelial))
    for (dn in names(designs)) {
      if (m == "bayesprism" && dn == "unadjusted") next
      fit <- eBayes(lmFit(X, designs[[dn]])); tt <- topTable(fit, coef = 2, n = Inf, sort.by = "none"); tt$gene <- rownames(tt)
      tts[[paste(k, m, dn, sep = "|")]] <- data.table(cohort = k, method = m, model = dn, gene = tt$gene, t = tt$t, p = tt$P.Value, fdr = tt$adj.P.Val, logFC = tt$logFC)
      U <- intersect(tt$gene, gs$symbol); sc <- abs(tt$t)[match(U, tt$gene)]
      for (gn in names(gold)) { ig <- U %in% gold[[gn]]
        o <- order(-sc); res[[length(res) + 1]] <- data.table(cohort = k, method = ifelse(dn == "unadjusted", "none", m), model = dn, gold = gn, n_gold = sum(ig), n_univ = length(U),
          auroc_absT = auc_rank(sc, ig), top500_hits = sum(ig[o[1:500]]), exp_top500 = 500 * mean(ig), n_fdr05 = sum(tt$adj.P.Val < 0.05)) } } } }
res <- rbindlist(res); fwrite(res, "processed/genetics/adjusted_de_vs_genetics.csv"); fwrite(rbindlist(tts), "processed/genetics/adjusted_de_tables.csv.gz")
print(res[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
