
# 45_ipf_audit.R  sigcalib v0.2.0 applied unchanged to published IPF signatures (see ANALYSIS_PLAN.txt)
# inputs: ipf/matrices/<GSE>.csv.gz and .labels.csv; ipf/signatures.csv; package source directory in SIGCALIB_R
suppressPackageStartupMessages(library(parallel))
for (f in c("core.R","calibration.R","qc.R")) source(file.path(Sys.getenv("SIGCALIB_R","vendor/sigcalib/R"), f))
NC <- as.integer(Sys.getenv("NCORES", "1"))
rd <- function(n) { X <- as.matrix(read.csv(gzfile(paste0("ipf/matrices/", n, ".csv.gz")), row.names = 1, check.names = FALSE))
  L <- read.csv(paste0("ipf/matrices/", n, ".labels.csv"), colClasses = "character"); stopifnot(identical(colnames(X), L$sample)); list(X = X, y = as.integer(L$y), sex = L$sex) }
REP <- c("GSE150910","GSE184316","GSE10667","GSE110147","GSE24206","GSE21369","GSE48149","GSE213001","GSE134692","GSE52463","GSE199949","GSE231693")
raw <- lapply(setNames(REP, REP), rd); co <- lapply(raw, function(z) prepare_cohort(z$X, z$y))
S <- read.csv("ipf/signatures.csv", colClasses = "character"); G <- strsplit(setNames(S$genes_hgnc, S$sig), " "); DI <- strsplit(setNames(S$nonexternal, S$sig), " ")
aud <- mclapply(S$sig, function(s) loco_audit(G[[s]], co, discovery = DI[[s]], B = 1000, seed = 1, return_null = TRUE), mc.cores = NC, mc.preschedule = FALSE)
names(aud) <- S$sig; stopifnot(!any(vapply(aud, inherits, TRUE, "try-error")))
saveRDS(aud, "ipf/audit_b1000.rds")
A <- do.call(rbind, lapply(S$sig, function(s) if (is.null(aud[[s]])) NULL else cbind(sig = s, aud[[s]])))
A$p_emp <- mapply(function(s, h, a) empirical_p(a, attr(aud[[s]], "null")[[h]]), A$sig, A$heldout, A$auc); write.csv(A, "ipf/audit_per_cohort.csv", row.names = FALSE)
aud <- aud[!vapply(aud, is.null, TRUE)]
rn <- null_replication_count(aud, R = 1000, seed = 1); write.csv(rn$observed, "ipf/replication_calls.csv", row.names = FALSE); write.csv(rn$summary, "ipf/null_corpus_summary.csv", row.names = FALSE)
write.csv(rn$null, "ipf/null_corpus_counts.csv", row.names = FALSE)
cat("cohort informativeness\n"); print(aggregate(cbind(null_q95, auc, null_median, informative) ~ heldout, A, function(v) round(c(med = median(v), mean = mean(v)), 3)))
cat("evaluable", nrow(rn$observed), "of", nrow(S), "\n"); print(rn$summary); print(quantile(rn$null[, "lenient"], c(.025, .975))); print(table(n_cohorts = rn$observed$n_cohorts, n_exceed = rn$observed$n_exceed))
cat("signature-cohort AUCs external+informative:", with(A, sum(external & informative)), "exceed", with(A, sum(external & informative & exceeds_null)), "\n")

