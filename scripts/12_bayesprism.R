# 12_bayesprism.R — BayesPrism deconvolution (preregistered primary composition method)
# Sensitivity check against the NNLS results of 06_summarize_audit.R (section 7/8).
# Reference: atlas_publication subsample exported by the aaa-sc python step (see bayesprism_methods.md):
#   processed/scrna/bayesprism_ref/{ref_counts_cells_x_genes.mtx, ref_genes.txt, ref_cells_meta.csv}
#   (<=400 cells per cell type, 12 types, dataset-balanced water-filling, seed 20261205, reference-absent genes removed)
# BayesPrism 2.2.3, GitHub Danko-Lab/BayesPrism commit 19052052a6f30833b27e2148294459b0ba2f923e,
#   installed to the project-local library below (the conda env library is read-only).
# Env vars: BP_MARKERS=1 (default; select.marker on) / 0 (all protein-coding genes, sensitivity run)
#           BP_COHORTS=comma-separated subset (default: all GSE*.rds)
.libPaths(c(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/Rlib_bayesprism"), .libPaths()))
suppressPackageStartupMessages({ library(BayesPrism); library(data.table); library(Matrix) })
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))   # harmonize_symbols(), auc_of(), D, P
A <- file.path(P, "audit"); RD <- file.path(P, "scrna/bayesprism_ref")
use_markers <- Sys.getenv("BP_MARKERS", "1") == "1"
tag <- if (use_markers) "" else "_allPC"
WD <- file.path(A, paste0("bayesprism", tag)); dir.create(WD, showWarnings = FALSE)
NC <- as.integer(Sys.getenv("NCORES", "1"))
TYPES <- c("B", "DC", "Endothelial", "Fibroblast", "Macrophage_Mono", "Mast", "NK", "Neutrophil", "Pericyte", "Plasma", "SMC", "T")
IMM <- c("Macrophage_Mono", "T", "B", "Plasma", "NK", "DC", "Neutrophil", "Mast")
log_ <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S"), " ", paste0(...)); cat(m, "\n"); cat(m, "\n", file = file.path(WD, "run_log.txt"), append = TRUE) }
log_("BayesPrism ", as.character(packageVersion("BayesPrism")), " | R ", R.version.string, " | markers=", use_markers)

## ---------- 1. single-cell reference ----------
sc.dat <- as.matrix(as(readMM(file.path(RD, "ref_counts_cells_x_genes.mtx")), "CsparseMatrix"))
meta <- fread(file.path(RD, "ref_cells_meta.csv"))
dimnames(sc.dat) <- list(meta$cell, readLines(file.path(RD, "ref_genes.txt")))
stopifnot(all(meta$celltype %in% TYPES), !anyDuplicated(colnames(sc.dat)))
lab <- meta$celltype
# BayesPrism upper-cases symbols; merge case-only duplicates (C2ORF15/C2orf15, ZHX1-C8ORF76/ZHX1-C8orf76 from
# different source datasets) by summing counts into the mixed-case (current HGNC) symbol.
up <- toupper(colnames(sc.dat)); dk <- unique(up[duplicated(up)])
for (u in dk) { j <- which(up == u); keep <- j[colnames(sc.dat)[j] != u][1]; if (is.na(keep)) keep <- j[1]
  sc.dat[, keep] <- rowSums(sc.dat[, j, drop = FALSE]); log_("merged case-duplicate genes: ", paste(colnames(sc.dat)[j], collapse = "+"), " -> ", colnames(sc.dat)[keep])
  drop <- setdiff(j, keep); sc.dat <- sc.dat[, -drop, drop = FALSE]; up <- up[-drop] }
log_("reference: ", nrow(sc.dat), " cells x ", ncol(sc.dat), " genes; per type: ", paste(names(table(lab)), table(lab), collapse = ", "))
sc.filt <- cleanup.genes(input = sc.dat, input.type = "count.matrix", species = "hs",
                         gene.group = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"), exp.cells = 5)
sc.pc <- select.gene.type(sc.filt, gene.type = "protein_coding")
log_("after cleanup.genes: ", ncol(sc.filt), " genes; protein-coding: ", ncol(sc.pc))
if (use_markers) {
  st <- get.exp.stat(sc.dat = sc.pc, cell.type.labels = lab, cell.state.labels = lab,
                     pseudo.count = 0.1, cell.count.cutoff = 50, n.cores = NC)
  sc.use <- select.marker(sc.dat = sc.pc, stat = st, pval.max = 0.01, lfc.min = 0.1)
  saveRDS(st, file.path(WD, "exp_stat.rds"))
} else sc.use <- sc.pc
log_("reference genes used: ", ncol(sc.use))
writeLines(colnames(sc.use), file.path(WD, "reference_genes_used.txt"))

## ---------- 2. bulk cohorts ----------
ids <- sub("\\.rds$", "", list.files(P, pattern = "^GSE.*rds$"))
sel <- Sys.getenv("BP_COHORTS", ""); if (nzchar(sel)) ids <- intersect(ids, strsplit(sel, ",")[[1]])
offs <- c(GSE183464 = 1, GSE269845 = 1)       # log2(FPKM+1) cohorts
for (k in ids) {
  f_out <- file.path(WD, paste0(k, "_theta.rds")); if (file.exists(f_out)) { log_(k, ": cached"); next }
  s <- readRDS(file.path(P, paste0(k, ".rds"))); X <- harmonize_symbols(s$expr); X <- X[!is.na(rownames(X)), , drop = FALSE]
  stopifnot(!anyDuplicated(rownames(X)))
  n_na <- sum(!complete.cases(X)); X <- X[complete.cases(X), , drop = FALSE]
  L <- 2^X - ifelse(k %in% names(offs), 1, 0); L[L < 0] <- 0
  bk <- t(L)
  t0 <- Sys.time()
  pr <- new.prism(reference = sc.use, mixture = bk, input.type = "count.matrix",
                  cell.type.labels = lab, cell.state.labels = lab, key = NULL,
                  outlier.cut = 0.01, outlier.fraction = 0.1)
  bp <- run.prism(prism = pr, n.cores = NC)
  th_f <- get.fraction(bp = bp, which.theta = "final", state.or.type = "type")
  th_1 <- get.fraction(bp = bp, which.theta = "first", state.or.type = "type")
  cv_f <- bp@posterior.theta_f@theta.cv
  saveRDS(list(theta_final = th_f, theta_first = th_1, theta_cv_final = cv_f, n_genes_used = ncol(pr@mixture),
               n_genes_bulk = nrow(X), n_genes_dropped_NA = n_na), f_out)
  log_(k, ": ", nrow(bk), " samples; bulk genes ", nrow(X), " (", n_na, " NA rows dropped); genes in model ", ncol(pr@mixture),
       "; ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
  rm(bp, pr); gc()
}

## ---------- 3. assemble proportions ----------
props <- rbindlist(lapply(ids, function(k) { r <- readRDS(file.path(WD, paste0(k, "_theta.rds"))); s <- readRDS(file.path(P, paste0(k, ".rds")))
  W <- r$theta_final[, TYPES, drop = FALSE]
  data.table(cohort = k, sample = rownames(W), group = s$pheno$group[match(rownames(W), s$pheno$sample)], n_markers = r$n_genes_used, W) }))
props[, immune := Macrophage_Mono + T + B + Plasma + NK + DC + Neutrophil + Mast]
stopifnot(!anyNA(props$group))
fwrite(props, file.path(A, paste0("deconv_bayesprism_props", tag, ".csv")))
print(props[, .(n = .N, SMC = round(mean(SMC), 3), Fibro = round(mean(Fibroblast), 3), Mac = round(mean(Macrophage_Mono), 3), immune = round(mean(immune), 3)), by = .(cohort, group)][order(cohort, group)])

## ---------- 4. composition AUC (informative cohorts), beside NNLS ----------
nn <- fread(file.path(P, "deconv_nnls_props.csv"))
cu <- fread(file.path(A, "composition_unfitted_auc.csv"))
s232 <- readRDS(file.path(P, "GSE232911.rds"))
compo_of <- function(pr) {
  c576 <- pr[cohort == "GSE57691" & group %in% c("AAA", "Control"), .(id = sample, SMC, immune, y = as.integer(group == "AAA"))]
  x <- pr[cohort == "GSE232911"][, patient := s232$pheno$patient[match(sample, s232$pheno$sample)]]
  c232 <- x[, .(SMC = mean(SMC), immune = mean(immune), y = as.integer(all(group == "AAA"))), by = .(id = patient)]
  list(GSE57691 = c576, GSE232911 = c232) }
cb <- compo_of(props); cn <- compo_of(nn)
auc <- rbindlist(lapply(names(cb), function(k) { b <- cb[[k]]; n <- cn[[k]][match(b$id, cn[[k]]$id)]; stopifnot(identical(b$y, n$y))
  data.table(cohort = k, n = nrow(b), n_AAA = sum(b$y), n_Control = sum(b$y == 0),
             auc_lowSMC_bayesprism = auc_of(-b$SMC, b$y), auc_highImmune_bayesprism = auc_of(b$immune, b$y),
             auc_immune_minus_SMC_bayesprism = auc_of(b$immune - b$SMC, b$y),
             auc_lowSMC_nnls = auc_of(-n$SMC, n$y), auc_highImmune_nnls = auc_of(n$immune, n$y),
             auc_lowSMC_nnls_reported = cu[cohort == k]$auc_lowSMC, auc_highImmune_nnls_reported = cu[cohort == k]$auc_highImmune,
             sig_median_auc_external = cu[cohort == k]$sig_median_auc) }))
auc[, best_single_bayesprism := pmax(auc_lowSMC_bayesprism, auc_highImmune_bayesprism)]
auc[, single_matches_or_beats_sig_median := best_single_bayesprism >= sig_median_auc_external]
print(auc[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
fwrite(auc, file.path(A, paste0("composition_unfitted_auc_bayesprism", tag, ".csv")))

## ---------- 5. agreement with NNLS ----------
CT <- c(TYPES, "immune")
m <- merge(props, nn, by = c("cohort", "sample"), suffixes = c(".bp", ".nn"))
stopifnot(nrow(m) == nrow(props), identical(m$group.bp, m$group.nn))
agr <- rbindlist(lapply(unique(m$cohort), function(k) { d <- m[cohort == k]; rbindlist(lapply(CT, function(ct) {
  b <- d[[paste0(ct, ".bp")]]; n <- d[[paste0(ct, ".nn")]]
  rho <- if (sd(b) > 0 && sd(n) > 0) suppressWarnings(cor(b, n, method = "spearman")) else NA_real_
  g <- d[, .(n = .N, mean_bayesprism = mean(get(paste0(ct, ".bp"))), mean_nnls = mean(get(paste0(ct, ".nn")))), by = .(group = group.bp)]
  cbind(data.table(cohort = k, celltype = ct, n_samples = nrow(d), spearman_rho = rho, mean_bayesprism_all = mean(b), mean_nnls_all = mean(n)), g) })) }))
setnames(agr, "n", "n_group")
fwrite(agr, file.path(A, paste0("bayesprism_vs_nnls_agreement", tag, ".csv")))

## ---------- 6. SMC lower in AAA than control (cohorts with controls) ----------
cmpd <- list(GSE57691 = c("AAA", "Control"), GSE7084 = c("AAA", "Control"), GSE183464 = c("AAA", "Control"), GSE202267 = c("AAA", "Control"),
             GSE269845 = c("AAA", "Control"), GSE47472 = c("AAA_neck", "Control"), GSE232911 = c("AAA", "Control"))
smc <- rbindlist(lapply(intersect(names(cmpd), ids), function(k) { rbindlist(lapply(list(bayesprism = props, nnls = nn), function(pp) {
  if (k == "GSE232911") { x <- compo_of(pp)$GSE232911; a <- x[y == 1]$SMC; c0 <- x[y == 0]$SMC; unit <- "patient" } else {
    a <- pp[cohort == k & group == cmpd[[k]][1]]$SMC; c0 <- pp[cohort == k & group == cmpd[[k]][2]]$SMC; unit <- "sample" }
  data.table(case_group = cmpd[[k]][1], unit = unit, n_case = length(a), n_control = length(c0), mean_SMC_case = mean(a), mean_SMC_control = mean(c0),
             median_SMC_case = median(a), median_SMC_control = median(c0), auc_lowSMC = auc_of(-c(a, c0), rep(1:0, c(length(a), length(c0)))),
             wilcox_p = suppressWarnings(wilcox.test(a, c0)$p.value)) }), idcol = "method")[, cohort := k] }))
setcolorder(smc, c("cohort", "method")); smc[, smc_lower_in_case := mean_SMC_case < mean_SMC_control]
print(smc[, lapply(.SD, function(x) if (is.numeric(x)) signif(x, 3) else x)])
fwrite(smc, file.path(A, paste0("bayesprism_smc_case_vs_control", tag, ".csv")))
log_("done")
