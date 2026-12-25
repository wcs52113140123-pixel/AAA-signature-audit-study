# 13_composition_within_aaa.R — does cell composition (SMC depletion) track within-AAA phenotypes
# (rupture, size, wall stress, thrombus coverage, biomechanics) where published signatures failed?
suppressPackageStartupMessages(library(data.table))
setwd(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),""))
auc <- function(s, y) { r <- rank(s); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
out <- list()
for (meth in c("nnls", "bayesprism")) {
  pr <- fread(if (meth == "nnls") "processed/deconv_nnls_props.csv" else "processed/audit/deconv_bayesprism_props.csv")
  if (!"immune" %in% names(pr)) pr[, immune := Macrophage_Mono + T + B + Plasma + NK + DC + Neutrophil + Mast]
  cat("\n######", meth, "\n")
  p <- readRDS("processed/GSE98278.rds")$pheno; d <- merge(pr[cohort == "GSE98278"], p[, c("sample", "subgroup")], by = "sample")
  y <- as.integer(d$group == "rAAA")
  out[[length(out) + 1]] <- data.table(method = meth, task = "rupture_GSE98278", n1 = sum(y), n0 = sum(!y), auc_lowSMC = auc(-d$SMC, y), auc_highImmune = auc(d$immune, y), p_SMC = wilcox.test(d$SMC[y == 1], d$SMC[y == 0])$p.value)
  print(table(d$group, d$subgroup))
  p <- readRDS("processed/GSE57691.rds")$pheno; d <- merge(pr[cohort == "GSE57691" & group == "AAA"], p[, c("sample", "subgroup")], by = "sample")
  y <- as.integer(d$subgroup == "large AAA")
  out[[length(out) + 1]] <- data.table(method = meth, task = "large_vs_small_GSE57691", n1 = sum(y), n0 = sum(!y), auc_lowSMC = auc(-d$SMC, y), auc_highImmune = auc(d$immune, y), p_SMC = wilcox.test(d$SMC[y == 1], d$SMC[y == 0])$p.value)
  p <- readRDS("processed/GSE205071.rds")$pheno; d <- merge(pr[cohort == "GSE205071"], p[, c("sample", "subgroup", "patient")], by = "sample")
  w <- dcast(d, patient ~ subgroup, value.var = "SMC", fun.aggregate = mean); w <- w[complete.cases(w)]
  out[[length(out) + 1]] <- data.table(method = meth, task = "paired_high_vs_low_stress_GSE205071", n1 = nrow(w), n0 = nrow(w),
    auc_lowSMC = mean(w$high_wall_stress < w$low_wall_stress), auc_highImmune = NA, p_SMC = wilcox.test(w$high_wall_stress, w$low_wall_stress, paired = TRUE)$p.value)
  p <- as.data.table(readRDS("processed/GSE232911.rds")$pheno); d <- merge(pr[cohort == "GSE232911"], p[, .(sample, subgroup, patient)], by = "sample")[group == "AAA"]
  d[, layer := tstrsplit(subgroup, "|", fixed = TRUE)[[1]]][, region := tstrsplit(subgroup, "|", fixed = TRUE)[[2]]]
  print(table(d$layer, d$region))
  for (L in unique(d$layer)) for (v in c("SMC", "immune")) {
    w <- dcast(d[layer == L], patient ~ region, value.var = v, fun.aggregate = mean); rg <- setdiff(names(w), "patient")
    if (length(rg) == 2) { w <- w[complete.cases(w)]
      out[[length(out) + 1]] <- data.table(method = meth, task = paste0("thrombus_", L, "_", v, "_GSE232911"), n1 = nrow(w), n0 = nrow(w),
        auc_lowSMC = mean(w[[rg[1]]] < w[[rg[2]]]), auc_highImmune = NA, p_SMC = wilcox.test(w[[rg[1]]], w[[rg[2]]], paired = TRUE)$p.value)
      cat(L, v, rg[1], round(median(w[[rg[1]]]), 3), "vs", rg[2], round(median(w[[rg[2]]]), 3), "n", nrow(w), "\n") } }
  p <- readRDS("processed/GSE165470.rds")$pheno; d <- merge(pr[cohort == "GSE165470"], p[, c("sample", "strain", "ilt_thickness", "tawss")], by = "sample")
  for (v in c("strain", "ilt_thickness", "tawss")) { ct <- suppressWarnings(cor.test(d$SMC, as.numeric(d[[v]]), method = "spearman"))
    out[[length(out) + 1]] <- data.table(method = meth, task = paste0("SMC_vs_", v, "_GSE165470"), n1 = nrow(d), n0 = NA, auc_lowSMC = ct$estimate, auc_highImmune = NA, p_SMC = ct$p.value) }
}
res <- rbindlist(out); fwrite(res, "processed/audit/composition_within_aaa.csv")
print(res[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
