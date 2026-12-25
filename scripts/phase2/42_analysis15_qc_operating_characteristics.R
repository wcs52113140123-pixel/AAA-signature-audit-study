# 42_analysis15_qc_operating_characteristics.R — Secondary analysis. operating characteristics of sigcalib QC functions
# (installed v0.1.0): qc_sex_concordance() and qc_marker_sanity().
# (ii) sex: cohorts with recorded sex (GSE7084, GSE183464) -> concordance; all bulk cohorts -> predicted sex split and
#      XIST-chrY correlation; label-swap simulation (swap k labels, 1,000 reps): sensitivity (swapped labels flagged)
#      and false-flag rate (unswapped labels flagged), using recorded labels (GSE7084, GSE183464) and, as an internal-
#      consistency reference, pseudo-truth labels in large cohorts (samples whose chrY and XIST percentiles agree).
# (iii) marker sanity: GSE57691 with a fraction f of rows whose values are randomly permuted among themselves
#      (probe-value misalignment), 500 reps per f; flag rules R1 = median of the 4 marker median-percentiles < 0.6,
#      R2 = any marker < 0.6, R3 = R1 or XIST-chrY correlation > -0.2 (sex-gene inversion/decoupling); false-flag
#      rate on all unpermuted cohorts; GSE47472 as known positive.
suppressPackageStartupMessages({ library(data.table); library(parallel) })
.libPaths(c(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/Rlib_sigcalib"), .libPaths())); library(sigcalib)
print(packageVersion("sigcalib"))
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
OUT <- file.path(D, "processed/audit/phase2"); RNGkind("L'Ecuyer-CMRG"); set.seed(42)
ids <- sub("\\.rds$", "", list.files(P, pattern = "^GSE.*rds$"))
M <- lapply(setNames(ids, ids), function(k) { s <- readRDS(file.path(P, paste0(k, ".rds"))); X <- harmonize_symbols(s$expr); X <- X[!is.na(rownames(X)) & complete.cases(X), , drop = FALSE]
  if (k == "GSE205071") X <- X[, apply(X, 2, var) > 0, drop = FALSE]   # GSM6204818 is a constant column (defect found in 40_analysis15)
  list(X = X, ph = s$pheno) })
## (ii) sex
sx <- rbindlist(lapply(ids, function(k) { X <- M[[k]]$X; ph <- M[[k]]$ph; lab <- NULL
  if ("sex" %in% names(ph)) { v <- tolower(ph$sex[match(colnames(X), ph$sample)]); lab <- ifelse(v %in% c("m", "male"), "male", ifelse(v %in% c("f", "female"), "female", NA)) }
  q <- qc_sex_concordance(X, lab); yg <- intersect(c("RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY"), rownames(X))
  data.table(cohort = k, n = ncol(X), y_genes_present = length(yg), xist_present = "XIST" %in% rownames(X), n_pred_male = sum(q$predicted == "male", na.rm = TRUE),
             n_pred_female = sum(q$predicted == "female", na.rm = TRUE), xist_chrY_cor = attr(q, "xist_chrY_cor"),
             n_labelled = if (is.null(lab)) 0L else sum(!is.na(lab)), n_discordant = if (is.null(lab)) NA_integer_ else sum(!q$concordant, na.rm = TRUE),
             chrY_gap = { s <- sort(q$chrY_pct); max(diff(s)) }) }))
fwrite(sx, file.path(OUT, "analysis15_sex_qc_by_cohort.csv")); print(sx[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
swap_sim <- function(X, truth, ks, R = 1000) { q <- qc_sex_concordance(X); pred <- q$predicted; n <- length(truth)
  rbindlist(lapply(ks, function(k) { m <- t(replicate(R, { sw <- sample.int(n, k); lab <- truth; lab[sw] <- ifelse(lab[sw] == "male", "female", "male")
    disc <- lab != pred; c(sens = mean(disc[sw]), ffr = if (n > k) mean(disc[-sw]) else NA) }))
    data.table(k_swapped = k, sensitivity = mean(m[, "sens"]), false_flag_rate = mean(m[, "ffr"], na.rm = TRUE)) })) }
sw <- list()
for (k in c("GSE7084", "GSE183464")) { ph <- M[[k]]$ph; X <- M[[k]]$X; v <- tolower(ph$sex[match(colnames(X), ph$sample)]); lab <- ifelse(v %in% c("m", "male"), "male", "female")
  sw[[k]] <- cbind(cohort = k, truth = "recorded_labels", n = ncol(X), swap_sim(X, lab, 1:4)) }
for (k in c("GSE57691", "GSE232911", "GSE98278", "GSE205071")) { X <- M[[k]]$X; q <- qc_sex_concordance(X)
  ok <- (q$chrY_pct > 0.6 & q$XIST_pct < 0.5) | (q$chrY_pct < 0.4 & q$XIST_pct > 0.5); if (sum(ok) < 6) next
  truth <- ifelse(q$chrY_pct[ok] > 0.5, "male", "female"); sw[[k]] <- cbind(cohort = k, truth = "pseudo_truth_chrY_XIST_agree", n = sum(ok), swap_sim(X[, ok, drop = FALSE], truth, 1:4)) }
sw <- rbindlist(sw); fwrite(sw, file.path(OUT, "analysis15_sex_label_swap_simulation.csv")); print(sw[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
## (iii) marker sanity under simulated misalignment
mk <- c("MYH11", "ACTA2", "CNN1", "TAGLN")
flags <- function(X) { m <- qc_marker_sanity(X, mk); s <- qc_sex_concordance(X); xc <- attr(s, "xist_chrY_cor")
  c(marker_median = median(m$median_pct), marker_min = min(m$median_pct), xist_chrY_cor = xc, R1 = median(m$median_pct) < 0.6, R2 = min(m$median_pct) < 0.6,
    R3 = (median(m$median_pct) < 0.6) || (!is.na(xc) && xc > -0.2)) }
real <- rbindlist(lapply(ids, function(k) as.data.table(as.list(flags(M[[k]]$X)))[, cohort := k])); fwrite(real, file.path(OUT, "analysis15_marker_qc_real_cohorts.csv"))
print(real[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
X0 <- M$GSE57691$X; fr <- c(0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1)
sim <- rbindlist(mclapply(fr, function(f) { set.seed(1000 * f + 7); m <- t(replicate(500, { X <- X0; if (f > 0) { r <- sample.int(nrow(X), round(f * nrow(X))); X[r, ] <- X[sample(r), ] }; flags(X) }))
  data.table(frac_rows_permuted = f, reps = nrow(m), detect_R1 = mean(m[, "R1"]), detect_R2 = mean(m[, "R2"]), detect_R3 = mean(m[, "R3"]),
             median_marker_pct = median(m[, "marker_median"]), median_xist_chrY_cor = median(m[, "xist_chrY_cor"], na.rm = TRUE)) }, mc.cores = 10))
fwrite(sim, file.path(OUT, "analysis15_marker_sanity_misalignment_simulation.csv")); print(sim[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
