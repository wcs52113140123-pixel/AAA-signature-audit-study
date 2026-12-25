# 13b_confound_checks.R — robustness of SMC-depletion associations: size confounding (rupture),
# patient clustering (GSE165470), deconvolution-free SMC marker score, and comparison with matched random gene sets.
suppressPackageStartupMessages(library(data.table))
setwd(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"")); source("scripts/03_audit_engine.R")
auc <- function(s, y) { r <- rank(s); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
smc_genes <- c("MYH11", "CNN1", "ACTA2", "TAGLN", "LMOD1", "SMTN", "MYOCD", "DES", "ACTG2", "SYNPO2")
mscore <- function(X) { g <- intersect(smc_genes, rownames(X)); R <- apply(X, 2, function(v) rank(v) / length(v)); colMeans(R[g, , drop = FALSE]) }
pr <- list(nnls = fread("processed/deconv_nnls_props.csv"), bayesprism = fread("processed/audit/deconv_bayesprism_props.csv"))
## 1. rupture: overall, and restricted to large AAA (size-matched)
s <- readRDS("processed/GSE98278.rds"); X <- harmonize_symbols(s$expr); ph <- as.data.table(s$pheno)
ph[, ms := mscore(X)[sample]]; for (m in names(pr)) ph[, (paste0("SMC_", m)) := pr[[m]][cohort == "GSE98278"]$SMC[match(sample, pr[[m]][cohort == "GSE98278"]$sample)]]
ph[, y := as.integer(group == "rAAA")]
for (sub in c("all", "large_only", "large_or_unknown")) {
  d <- switch(sub, all = ph, large_only = ph[grepl("large", subgroup)], large_or_unknown = ph[!grepl("intermediate", subgroup)])
  cat(sprintf("rupture [%s] n=%d (r=%d): AUC lowSMC NNLS %.3f | BayesPrism %.3f | marker score %.3f ; p(marker)=%.3g\n", sub, nrow(d), sum(d$y),
      auc(-d$SMC_nnls, d$y), auc(-d$SMC_bayesprism, d$y), auc(-d$ms, d$y), wilcox.test(d$ms[d$y == 1], d$ms[d$y == 0])$p.value)) }
## matched random gene-set null for the 10-gene SMC marker score in the rupture task (unsigned, low score = rupture)
dec <- cut(rank(rowMeans(X)), 10, labels = FALSE); names(dec) <- rownames(X); g <- intersect(smc_genes, rownames(X))
R <- apply(X, 2, function(v) rank(v) / length(v)); pool <- split(names(dec), dec); set.seed(3)
nul <- replicate(2000, { rg <- vapply(dec[g], function(k) sample(pool[[as.character(k)]], 1), ""); a <- auc(-colMeans(R[rg, ]), ph$y); max(a, 1 - a) })
obs <- auc(-ph$ms, ph$y); cat(sprintf("rupture marker-score AUC %.3f vs matched random sets (best direction): median %.3f, q95 %.3f, empirical p %.4f\n", obs, median(nul), quantile(nul, .95), mean(nul >= obs)))
## 2. GSE165470: patient structure; patient-level aggregation
s <- readRDS("processed/GSE165470.rds"); ph <- as.data.table(s$pheno); X <- harmonize_symbols(s$expr); ph[, ms := mscore(X)[sample]]
ph[, SMC_nnls := pr$nnls[cohort == "GSE165470"]$SMC[match(sample, pr$nnls[cohort == "GSE165470"]$sample)]]
ph[, `:=`(ilt = as.numeric(ilt_thickness), tawss = as.numeric(tawss), strain = as.numeric(strain))]
print(ph[, .(n_sections = .N), by = patient])
for (v in c("ilt", "tawss", "strain")) { c1 <- suppressWarnings(cor.test(ph$ms, ph[[v]], method = "spearman"))
  # within-patient: centre by patient mean (patients with >=2 sections)
  q <- ph[, if (.N >= 2) .(ms_c = ms - mean(ms), v_c = get(v) - mean(get(v))), by = patient]
  c2 <- if (nrow(q) >= 4) suppressWarnings(cor.test(q$ms_c, q$v_c, method = "spearman")) else NULL
  cat(sprintf("GSE165470 marker score vs %s: rho %.2f p %.3g | within-patient rho %s (n=%d)\n", v, c1$estimate, c1$p.value,
      if (is.null(c2)) "NA" else sprintf("%.2f p %.3g", c2$estimate, c2$p.value), nrow(q))) }
## 3. thrombus coverage (GSE232911 media, paired by patient) with the marker score
s <- readRDS("processed/GSE232911.rds"); ph <- as.data.table(s$pheno); X <- harmonize_symbols(s$expr); ph[, ms := mscore(X)[sample]]
ph <- ph[group == "AAA"][, `:=`(layer = tstrsplit(subgroup, "|", fixed = TRUE)[[1]], region = tstrsplit(subgroup, "|", fixed = TRUE)[[2]])]
for (L in c("Media", "Adventitia")) { w <- dcast(ph[layer == L], patient ~ region, value.var = "ms", fun.aggregate = mean); w <- w[complete.cases(w)]
  t <- wilcox.test(w[["Thrombus-covered"]], w[["Thrombus-free"]], paired = TRUE)
  cat(sprintf("GSE232911 %s marker score: thrombus-covered < free in %.0f%% of %d patients, paired p %.3g\n", L, 100 * mean(w[["Thrombus-covered"]] < w[["Thrombus-free"]]), nrow(w), t$p.value)) }
