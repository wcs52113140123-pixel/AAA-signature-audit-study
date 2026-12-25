# 40_analysis15_overlap_scan.R — Secondary analysis. sample duplicate/overlap scan across all bulk cohorts.
# (a) Label-based scan: harmonised symbols; genes shared by each pair of cohorts; within-sample rank normalisation
#     (percentiles); Pearson r for every sample pair (within and between cohorts); flag r > 0.99.
# (b) Exports GSE47472 / GSE57691 matrices for a label-free test (41_analysis15_label_free_overlap.py), because the
#     GSE47472 matrix is known to be probe-value misaligned, which makes a gene-label-based comparison blind.
suppressPackageStartupMessages({ library(data.table) })
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
OUT <- file.path(D, "processed/audit/phase2"); dir.create(file.path(OUT, "analysis15"), showWarnings = FALSE)
ids <- sub("\\.rds$", "", list.files(P, pattern = "^GSE.*rds$"))
M <- lapply(setNames(ids, ids), function(k) { s <- readRDS(file.path(P, paste0(k, ".rds"))); X <- harmonize_symbols(s$expr); X <- X[!is.na(rownames(X)) & complete.cases(X), , drop = FALSE]
  list(X = X, ph = s$pheno) })
pairs <- CJ(a = ids, b = ids)[a <= b]
res <- rbindlist(lapply(seq_len(nrow(pairs)), function(i) { a <- pairs$a[i]; b <- pairs$b[i]; g <- intersect(rownames(M[[a]]$X), rownames(M[[b]]$X)); if (length(g) < 1000) return(NULL)
  Ra <- apply(M[[a]]$X[g, , drop = FALSE], 2, function(v) rank(v) / length(v)); Rb <- apply(M[[b]]$X[g, , drop = FALSE], 2, function(v) rank(v) / length(v))
  C <- cor(Ra, Rb); d <- as.data.table(as.table(C)); setnames(d, c("sample_a", "sample_b", "r")); d[, `:=`(sample_a = as.character(sample_a), sample_b = as.character(sample_b))]
  if (a == b) d <- d[sample_a < sample_b]
  d[, `:=`(cohort_a = a, cohort_b = b, n_genes = length(g))]
  d[, group_a := M[[a]]$ph$group[match(sample_a, M[[a]]$ph$sample)]][, group_b := M[[b]]$ph$group[match(sample_b, M[[b]]$ph$sample)]] }))
fwrite(res, file.path(OUT, "analysis15/analysis15_sample_pair_correlations.csv.gz"))
summ <- res[, .(n_pairs = .N, n_na = sum(is.na(r)), n_genes = n_genes[1], r_median = median(r, na.rm = TRUE), r_q99 = quantile(r, .99, na.rm = TRUE), r_max = max(r, na.rm = TRUE), n_r_gt_0.99 = sum(r > 0.99, na.rm = TRUE), n_r_gt_0.98 = sum(r > 0.98, na.rm = TRUE)), by = .(cohort_a, cohort_b)]
cat("NA correlations (zero-variance rank vectors):\n"); print(res[is.na(r), .N, by = .(cohort_a, cohort_b)]); print(unique(res[is.na(r), sample_a]))
fwrite(summ, file.path(OUT, "analysis15_overlap_scan_summary.csv"))
print(summ[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 4) else x)], nrows = 100)
cat("\nflagged pairs r > 0.99:\n"); print(res[!is.na(r) & r > 0.99][order(-r)][1:min(.N, 40)])
cat("\nGSE47472 x GSE57691 by group:\n"); print(res[cohort_a == "GSE47472" & cohort_b == "GSE57691", .(n = .N, r_med = median(r, na.rm = TRUE), r_max = max(r, na.rm = TRUE)), by = .(group_a, group_b)])
# exports for label-free test
for (k in c("GSE47472", "GSE57691")) { s <- readRDS(file.path(P, paste0(k, ".rds"))); fwrite(data.table(gene = rownames(s$expr), s$expr), file.path(OUT, "analysis15", paste0(k, "_expr_raw.csv.gz"))); fwrite(s$pheno, file.path(OUT, "analysis15", paste0(k, "_pheno.csv"))) }
s1 <- readRDS(file.path(P, "GSE47472.rds"))$expr; s2 <- readRDS(file.path(P, "GSE57691.rds"))$expr
cat("raw rows:", nrow(s1), nrow(s2), " identical rowname sets:", setequal(rownames(s1), rownames(s2)), " identical order:", identical(rownames(s1), rownames(s2)), "\n")
