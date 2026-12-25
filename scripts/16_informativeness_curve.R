# 16_informativeness_curve.R — how large must an AAA-vs-control validation cohort be before a signature can beat
# matched random gene sets? Subsample n cases + n controls from the two informative cohorts and compute the
# 95th percentile of random-gene-set AUCs (signature sizes 4 and 10; directions learned on the other cohorts).
suppressPackageStartupMessages({ library(data.table); library(parallel) })
setwd(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"")); source("scripts/03_audit_engine.R")
coh <- load_primary(); set.seed(20261206)
grid <- CJ(cohort = c("GSE57691", "GSE232911"), n = c(3, 4, 5, 6, 8, 10), k = c(4, 10), rep = 1:20)
grid <- grid[!(cohort == "GSE57691" & n > 10)]
run <- function(i) { r <- grid[i]; h <- r$cohort; C <- coh[[h]]; train <- setdiff(names(coh), h)
  set.seed(1000 + i); i1 <- sample(which(C$y == 1), r$n); i0 <- sample(which(C$y == 0), min(r$n, sum(C$y == 0))); ix <- c(i1, i0); y <- C$y[ix]
  genes <- rownames(C$R); aucs <- replicate(200, { g <- sample(genes, r$k); d <- learn_direction(g, coh, train); d[is.na(d)] <- 0
    auc_of(score_set(C$R[, ix, drop = FALSE], g[d > 0], g[d < 0]), y) })
  data.table(cohort = h, n_per_group = r$n, sig_size = r$k, rep = r$rep, null_median = median(aucs, na.rm = TRUE), null_q95 = quantile(aucs, .95, na.rm = TRUE), frac_auc1 = mean(aucs >= 0.999, na.rm = TRUE)) }
res <- rbindlist(mclapply(seq_len(nrow(grid)), run, mc.cores = as.integer(Sys.getenv("NCORES", "1"))))
fwrite(res, "processed/audit/informativeness_curve.csv")
s <- res[, .(null_median = round(median(null_median), 3), null_q95 = round(median(null_q95), 3), frac_q95_eq1 = round(mean(null_q95 >= 0.999), 2)), by = .(cohort, sig_size, n_per_group)][order(cohort, sig_size, n_per_group)]
print(s); fwrite(s, "processed/audit/informativeness_curve_summary.csv")
