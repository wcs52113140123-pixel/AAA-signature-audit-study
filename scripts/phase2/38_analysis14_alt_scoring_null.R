# 38_analysis14_alt_scoring_null.R — Secondary analysis. concordance of the replicating set under alternative scoring and null.
# Scoring: rank (engine; mean within-sample percentile, up minus down), meanz (genes z-scored across samples of the
# held-out cohort; mean z up minus mean z down), ssgsea (closed-form single-sample GSEA, alpha = 0.25, up minus down;
# validated against GSVA::ssgseaParam). Null: matched (size + expression decile; engine) or unmatched (uniform
# random genes of the same size). Directions learned on training cohorts (LOCO) for observed and null sets alike.
# B = 1000 per signature x informative external cohort; lenient rule (exceed q95 in >= half of informative cohorts).
suppressPackageStartupMessages({ library(data.table); library(parallel) })
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
OUT <- file.path(D, "processed/audit/phase2"); coh <- readRDS(file.path(OUT, "cohorts_primary_publication.rds")); RNGkind("L'Ecuyer-CMRG")
sa <- fread(file.path(D, "meta/signature_atlas_full.csv"))[eligible == "yes"]
gl <- fread(file.path(D, "meta/signature_genes_long.csv"))[stage == "final" & hgnc_symbol != "" & hgnc_mapping != "ambiguous_alias"]
sigs <- lapply(split(gl, gl$pmid), function(d) unique(d$hgnc_symbol)); sigs <- sigs[names(sigs) %in% as.character(sa$pmid)]
disc_of <- function(pm) { r <- sa[pmid == as.integer(pm)]; unique(regmatches(r$training_datasets, gregexpr("GSE[0-9]+", r$training_datasets))[[1]]) }
INF <- c("GSE57691", "GSE232911")
prep <- lapply(coh[INF], function(c) { Z <- t(scale(t(c$X))); G <- nrow(c$X)
  P <- apply(c$X, 2, function(v) G - rank(-v, ties.method = "first") + 1)   # rank value, G = highest expression
  list(Z = Z, P = P, G = G) })
for (h in INF) { rownames(prep[[h]]$P) <- rownames(coh[[h]]$X) }
ssg1 <- function(P, G, s) { if (!length(s)) return(0); R <- P[s, , drop = FALSE]; w <- R^0.25; W <- colSums(w); k <- length(s)
  # sum over positions of P_hit minus P_miss, positions ordered by decreasing expression (pos = G - R + 1 -> G - pos + 1 = R)
  hit <- colSums(w * R) / W; miss <- (G * (G + 1) / 2 - colSums(R)) / (G - k); hit - miss }
score_alt <- function(method, h, up, dn) { c <- coh[[h]]; pp <- prep[[h]]
  if (method == "rank") return(score_set(c$R, up, dn))
  if (method == "meanz") { s <- 0; if (length(up)) s <- s + colMeans(pp$Z[up, , drop = FALSE]); if (length(dn)) s <- s - colMeans(pp$Z[dn, , drop = FALSE]); return(s) }
  ssg1(pp$P, pp$G, up) - (if (length(dn)) ssg1(pp$P, pp$G, dn) else 0) }
eval_set <- function(g, h, methods) { tr <- setdiff(names(coh), h); d <- learn_direction(g, coh, tr); d[is.na(d)] <- 0; up <- g[d > 0]; dn <- g[d < 0]
  sapply(methods, function(m) auc_of(score_alt(m, h, up, dn), coh[[h]]$y)) }
## validation of closed-form ssGSEA against GSVA
val <- tryCatch({ suppressPackageStartupMessages(library(GSVA)); h <- "GSE57691"; set.seed(5); gsl <- lapply(1:5, function(i) sample(rownames(coh[[h]]$X), 6))
  names(gsl) <- paste0("s", 1:5); gv <- gsva(ssgseaParam(coh[[h]]$X, gsl, normalize = FALSE), verbose = FALSE)
  mine <- t(sapply(gsl, function(s) ssg1(prep[[h]]$P, prep[[h]]$G, s)))
  sapply(1:5, function(i) cor(gv[i, ], mine[i, ])) }, error = function(e) paste("GSVA check failed:", conditionMessage(e)))
cat("ssGSEA closed form vs GSVA (per-set Pearson r across samples):", paste(round(as.numeric(val), 6), collapse = " "), "\n")
METH <- c("rank", "meanz", "ssgsea")
run <- function(pm) { g0 <- sigs[[pm]]; ext <- setdiff(INF, disc_of(pm)); out <- list(); set.seed(as.integer(pm) %% 100000L)
  for (h in ext) { c <- coh[[h]]; g <- intersect(g0, rownames(c$R)); if (length(g) < max(1, ceiling(0.5 * length(g0)))) next
    obs <- eval_set(g, h, METH); pool <- split(names(c$decile), c$decile); allg <- rownames(c$R)
    nm <- t(replicate(1000, eval_set(unique(vapply(c$decile[g], function(k) sample(pool[[as.character(k)]], 1), "")), h, METH)))
    nu <- t(replicate(1000, eval_set(sample(allg, length(g)), h, METH)))
    for (m in METH) for (nl in c("matched", "unmatched")) { v <- if (nl == "matched") nm[, m] else nu[, m]
      out[[length(out) + 1]] <- data.table(sig_id = pm, heldout = h, scoring = m, null = nl, auc = obs[[m]], null_q95 = quantile(v, .95, na.rm = TRUE),
                                           null_median = median(v, na.rm = TRUE), p_emp = (1 + sum(v >= obs[[m]], na.rm = TRUE)) / (sum(!is.na(v)) + 1)) } }
  rbindlist(out) }
t0 <- Sys.time(); res <- rbindlist(mclapply(names(sigs), run, mc.cores = as.integer(Sys.getenv("NCORES", "1")), mc.preschedule = FALSE)); cat("alt scoring", format(Sys.time() - t0), "\n")
res[, exceed := auc > null_q95]; fwrite(res, file.path(OUT, "analysis14_alt_scoring_null_evaluations.csv"))
ps <- res[, .(n_inf_ext = .N, n_exceed = sum(exceed)), by = .(sig_id, scoring, null)][, replicates := n_exceed >= ceiling(n_inf_ext / 2)]
base <- ps[scoring == "rank" & null == "matched", .(sig_id, base = replicates)]
cc <- merge(ps, base, by = "sig_id")[, { a <- sum(replicates & base); b <- sum(replicates & !base); c_ <- sum(!replicates & base); d <- sum(!replicates & !base); n <- .N
  po <- (a + d) / n; pe <- ((a + b) * (a + c_) + (c_ + d) * (b + d)) / n^2
  .(n_signatures = n, n_replicating = a + b, expected_under_null_approx = round(sum(1 - 0.95^n_inf_ext), 1), overlap_with_baseline = a, only_this = b, only_baseline = c_,
    jaccard = a / (a + b + c_), kappa = (po - pe) / (1 - pe)) }, by = .(scoring, null)]
fwrite(cc, file.path(OUT, "analysis14_alt_scoring_null_concordance.csv")); print(cc[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
wide <- dcast(ps, sig_id ~ scoring + null, value.var = "replicates"); fwrite(wide, file.path(OUT, "analysis14_alt_scoring_null_replicating_sets.csv"))
cat("signatures replicating under all 6 variants:", sum(apply(wide[, -1], 1, all)), " under >=1 variant:", sum(apply(wide[, -1], 1, any)), "\n")
cat("median AUC by scoring (informative external):\n"); print(res[null == "matched", .(median_auc = round(median(auc), 3), median_null_median = round(median(null_median), 3)), by = .(scoring, heldout)])
print(res[, .(median_null_median = round(median(null_median), 3), median_null_q95 = round(median(null_q95), 3)), by = .(scoring, null, heldout)])
