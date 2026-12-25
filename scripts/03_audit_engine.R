# 03_audit_engine.R — leave-one-cohort-out (LOCO) audit of gene signatures vs matched random gene sets
suppressPackageStartupMessages({ library(data.table); library(pROC) })
D <- paste0(Sys.getenv("AAA_AUDIT_ROOT","."),""); P <- file.path(D, "processed")

## ---------- 0. gene-symbol harmonization (publication) ----------
## Cohort annotations use HGNC symbols from different years (e.g. FAM129A vs NIBAN1, IL8 vs CXCL8).
## Non-current symbols are mapped to the current HGNC symbol when the alias is unique (org.Hs.eg.db);
## rows collapsing onto the same symbol are averaged. Disable with AUDIT_HARMONIZE=0.
harmonize_symbols <- function(X) {
  if (Sys.getenv("AUDIT_HARMONIZE", "1") == "0") return(X)
  suppressPackageStartupMessages(library(org.Hs.eg.db))
  rn <- rownames(X); cur <- keys(org.Hs.eg.db, "SYMBOL"); nc <- unique(rn[!rn %in% cur & !is.na(rn)])
  al <- tryCatch(suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = nc, keytype = "ALIAS", columns = "SYMBOL")), error = function(e) NULL)
  if (is.null(al) || !nrow(al)) return(X)
  al <- al[!is.na(al$SYMBOL), ]; tb <- table(al$ALIAS); al <- al[al$ALIAS %in% names(tb)[tb == 1], ]
  new <- rn; hit <- match(rn, al$ALIAS); new[!is.na(hit)] <- al$SYMBOL[hit[!is.na(hit)]]
  if (!anyDuplicated(new)) { rownames(X) <- new; return(X) }
  X <- rowsum(X, new, reorder = FALSE) / as.vector(table(new)[unique(new)]); X
}

## ---------- 1. primary case-control cohorts (preregistered) ----------
load_primary <- function() {
  rd <- function(id) { s <- readRDS(file.path(P, paste0(id, ".rds"))); s$expr <- harmonize_symbols(s$expr); s }
  out <- list()
  # GSE57691: AAA vs organ-donor controls (AOD kept aside for sensitivity)
  s <- rd("GSE57691"); k <- s$pheno$group %in% c("AAA", "Control")
  out$GSE57691 <- list(X = s$expr[, k], y = as.integer(s$pheno$group[k] == "AAA"))
  s <- rd("GSE7084");  out$GSE7084  <- list(X = s$expr, y = as.integer(s$pheno$group == "AAA"))
  s <- rd("GSE183464"); out$GSE183464 <- list(X = s$expr, y = as.integer(s$pheno$group == "AAA"))
  s <- rd("GSE202267"); k <- s$pheno$group %in% c("AAA", "Control")
  out$GSE202267 <- list(X = s$expr[, k], y = as.integer(s$pheno$group[k] == "AAA"))
  s <- rd("GSE269845"); k <- s$pheno$group %in% c("AAA", "Control")          # thrombus samples excluded
  out$GSE269845 <- list(X = s$expr[, k], y = as.integer(s$pheno$group[k] == "AAA"))
  # GSE232911: average all samples of a patient/donor -> one profile per individual
  s <- rd("GSE232911"); pid <- s$pheno$patient
  Xp <- sapply(split(seq_along(pid), pid), function(ix) rowMeans(s$expr[, ix, drop = FALSE]))
  yp <- tapply(s$pheno$group == "AAA", pid, function(v) as.integer(all(v)))[colnames(Xp)]
  out$GSE232911 <- list(X = Xp, y = as.integer(yp))
  # sensitivity: drop cohorts listed in AUDIT_EXCLUDE (comma-separated GSE ids)
  excl <- strsplit(Sys.getenv("AUDIT_EXCLUDE", ""), ",")[[1]]; out <- out[setdiff(names(out), excl)]
  # drop genes with no variance; add rank matrices (within-sample percentile) and expression deciles
  lapply(out, function(c) {
    c$X <- c$X[apply(c$X, 1, function(v) var(v, na.rm = TRUE) > 0 && !anyNA(v)), , drop = FALSE]
    c$R <- apply(c$X, 2, function(v) (rank(v) - 0.5) / length(v))
    c$decile <- cut(rank(rowMeans(c$X)), 10, labels = FALSE); names(c$decile) <- rownames(c$X)
    y <- c$y; m1 <- rowMeans(c$X[, y == 1, drop = FALSE]); m0 <- rowMeans(c$X[, y == 0, drop = FALSE])
    v1 <- apply(c$X[, y == 1, drop = FALSE], 1, var); v0 <- apply(c$X[, y == 0, drop = FALSE], 1, var)
    sdp <- sqrt((v1 + v0) / 2); c$smd <- ifelse(is.finite(sdp) & sdp > 0, (m1 - m0) / sdp, 0)
    c
  })
}

## ---------- 1b. within-AAA secondary tasks (preregistration amendment) ----------
finish_cohort <- function(c) {
  c$X <- c$X[apply(c$X, 1, function(v) !anyNA(v) && var(v) > 0), , drop = FALSE]
  c$R <- apply(c$X, 2, function(v) (rank(v) - 0.5) / length(v))
  c$decile <- cut(rank(rowMeans(c$X)), 10, labels = FALSE); names(c$decile) <- rownames(c$X)
  y <- c$y; m1 <- rowMeans(c$X[, y == 1, drop = FALSE]); m0 <- rowMeans(c$X[, y == 0, drop = FALSE])
  v1 <- apply(c$X[, y == 1, drop = FALSE], 1, var); v0 <- apply(c$X[, y == 0, drop = FALSE], 1, var)
  sdp <- sqrt((v1 + v0) / 2); c$smd <- ifelse(is.finite(sdp) & sdp > 0, (m1 - m0) / sdp, 0); c
}
load_secondary <- function() {
  rd <- function(id) { s <- readRDS(file.path(P, paste0(id, ".rds"))); s$expr <- harmonize_symbols(s$expr); s }
  s <- rd("GSE98278"); t1 <- finish_cohort(list(X = s$expr, y = as.integer(s$pheno$group == "rAAA")))
  s <- rd("GSE57691"); k <- s$pheno$group == "AAA"
  t2 <- finish_cohort(list(X = s$expr[, k], y = as.integer(s$pheno$subgroup[k] == "large AAA")))
  s <- rd("GSE205071"); t3 <- finish_cohort(list(X = s$expr, y = as.integer(s$pheno$subgroup == "high_wall_stress"), pair = s$pheno$patient))
  list(rupture_GSE98278 = t1, large_vs_small_GSE57691 = t2, high_vs_low_stress_GSE205071 = t3)
}
# For a secondary task, direction cannot be learned from other cohorts of the same task (single cohort);
# use the direction implied by AAA-vs-control in the primary cohorts (disease-up genes expected higher in
# rupture / large / high stress), which is fixed before seeing the task labels.
eval_task <- function(genes, task, dir_cohorts, B = 1000, seed = 1) {
  set.seed(seed); present <- intersect(genes, rownames(task$R)); if (!length(present)) return(NULL)
  dir <- learn_direction(present, dir_cohorts, names(dir_cohorts)); dir[is.na(dir)] <- 0
  obs <- auc_of(score_set(task$R, present[dir > 0], present[dir < 0]), task$y)
  pool <- split(names(task$decile), task$decile); dec <- task$decile[present]
  nul <- replicate(B, { rg <- unique(vapply(dec, function(d) sample(pool[[as.character(d)]], 1), "")); d <- learn_direction(rg, dir_cohorts, names(dir_cohorts)); d[is.na(d)] <- 0
                         auc_of(score_set(task$R, rg[d > 0], rg[d < 0]), task$y) })
  data.frame(n_present = length(present), auc = obs, null_median = median(nul, na.rm = TRUE), null_q95 = quantile(nul, 0.95, na.rm = TRUE),
             pct_vs_null = mean(nul < obs, na.rm = TRUE))
}

## ---------- 2. scoring ----------
smd <- function(x, y) { m1 <- mean(x[y == 1]); m0 <- mean(x[y == 0]); s <- sqrt((var(x[y == 1]) + var(x[y == 0])) / 2); if (!is.finite(s) || s == 0) 0 else (m1 - m0) / s }
# direction per gene learned from training cohorts only (mean SMD sign); genes absent everywhere get 0 weight
learn_direction <- function(genes, cohorts, train) {
  M <- sapply(train, function(k) cohorts[[k]]$smd[genes])          # genes x train (NA if absent)
  if (is.null(dim(M))) M <- matrix(M, nrow = length(genes))
  d <- sign(rowMeans(M, na.rm = TRUE)); d[!is.finite(d)] <- 0; names(d) <- genes; d
}
# rank-based signed score: mean percentile rank of up genes minus mean of down genes (uncentred singscore equivalent)
score_set <- function(R, up, dn) {
  up <- intersect(up, rownames(R)); dn <- intersect(dn, rownames(R))
  if (!length(up) && !length(dn)) return(rep(NA_real_, ncol(R)))
  s <- numeric(ncol(R)); if (length(up)) s <- s + colMeans(R[up, , drop = FALSE]); if (length(dn)) s <- s - colMeans(R[dn, , drop = FALSE]); s
}
auc_of <- function(score, y) {
  if (length(unique(y)) < 2 || all(is.na(score)) || length(score) != length(y)) return(NA_real_)
  # rank-based (Mann-Whitney) AUC: fast and identical to pROC for direction "<"
  r <- rank(score); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

## ---------- 3. LOCO evaluation of one gene set ----------
# genes: character; discovery: cohorts the source paper used (excluded from 'external' tests, but may be used for training)
loco_eval <- function(genes, cohorts, min_frac = 0.5, given_dir = NULL) {
  ids <- names(cohorts)
  res <- lapply(ids, function(h) {
    train <- setdiff(ids, h); Rh <- cohorts[[h]]$R
    present <- intersect(genes, rownames(Rh)); if (length(present) < max(1, ceiling(min_frac * length(genes)))) return(data.frame(heldout = h, n_present = length(present), auc = NA))
    dir <- if (!is.null(given_dir)) given_dir[present] else learn_direction(present, cohorts, train)
    dir[is.na(dir)] <- 0
    sc <- score_set(Rh, present[dir > 0], present[dir < 0])
    data.frame(heldout = h, n_present = length(present), auc = auc_of(sc, cohorts[[h]]$y))
  })
  do.call(rbind, res)
}

## ---------- 4. matched random null ----------
# for each held-out cohort, draw gene sets matched on size and expression decile (decile taken in that cohort)
null_eval <- function(genes, cohorts, B = 1000, seed = 1, min_frac = 0.5) {
  set.seed(seed); ids <- names(cohorts)
  out <- matrix(NA_real_, B, length(ids), dimnames = list(NULL, ids))
  for (h in ids) {
    c <- cohorts[[h]]; present <- intersect(genes, rownames(c$R))
    if (length(present) < max(1, ceiling(min_frac * length(genes)))) next
    pool <- split(names(c$decile), c$decile); dec <- c$decile[present]
    train <- setdiff(ids, h)
    for (b in seq_len(B)) {
      rg <- vapply(dec, function(d) sample(pool[[as.character(d)]], 1), "")
      rg <- unique(rg)
      dir <- learn_direction(rg, cohorts, train); dir[is.na(dir)] <- 0
      out[b, h] <- auc_of(score_set(c$R, rg[dir > 0], rg[dir < 0]), c$y)
    }
  }
  out
}

## ---------- 5. summarise one signature ----------
audit_signature <- function(sig_id, genes, cohorts, discovery = character(0), B = 1000, seed = 1) {
  obs <- loco_eval(genes, cohorts); nul <- null_eval(genes, cohorts, B = B, seed = seed)
  obs$null_q95 <- apply(nul, 2, quantile, 0.95, na.rm = TRUE)[obs$heldout]
  obs$null_median <- apply(nul, 2, median, na.rm = TRUE)[obs$heldout]
  obs$pct_vs_null <- sapply(seq_len(nrow(obs)), function(i) if (is.na(obs$auc[i])) NA else mean(nul[, obs$heldout[i]] < obs$auc[i], na.rm = TRUE))
  obs$external <- !(obs$heldout %in% discovery)
  obs$sig_id <- sig_id; obs$n_genes <- length(genes)
  obs
}
