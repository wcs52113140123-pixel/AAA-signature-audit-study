# 39c_analysis07_bayesprism_mixtures.R — Secondary analysis. BayesPrism (2.2.3, settings as 12_bayesprism.R) on pseudo-bulk mixtures.
# LODO: reference = <=400 cells/type from the 3 datasets other than the mixture source (39a), cleanup.genes,
# protein-coding, get.exp.stat (pseudo.count 0.1, cell.count.cutoff 50), select.marker (pval 0.01, lfc 0.1).
# Mixtures as counts (count model valid) and as array-like 2^X (X = log2(20 + 0.5 CPM^0.8) + N(0, 0.15), same
# transform/seed as 39b). Also: the study's full reference (all 4 datasets; in-sample, optimistic) on count mixtures.
.libPaths(c(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/Rlib_bayesprism"), .libPaths()))
suppressPackageStartupMessages({ library(BayesPrism); library(data.table); library(Matrix) })
D <- paste0(Sys.getenv("AAA_AUDIT_ROOT","."),""); MX <- file.path(D, "processed/audit/phase2/analysis07_mixtures"); NC <- as.integer(Sys.getenv("NCORES", "1"))
genes <- readLines(file.path(MX, "genes.txt")); truth <- fread(file.path(MX, "mixtures_truth.csv"))
Mc <- as(readMM(file.path(MX, "mixtures_counts_genes_x_mixtures.mtx")), "CsparseMatrix"); dimnames(Mc) <- list(genes, truth$mixture)
merge_case <- function(m, bycol = TRUE) {   # m: cells/samples x genes; merge case-only duplicate symbols as in 12_bayesprism.R
  up <- toupper(colnames(m)); dk <- unique(up[duplicated(up)])
  for (u in dk) { j <- which(up == u); keep <- j[colnames(m)[j] != u][1]; if (is.na(keep)) keep <- j[1]
    m[, keep] <- rowSums(m[, j, drop = FALSE]); drop <- setdiff(j, keep); m <- m[, -drop, drop = FALSE]; up <- up[-drop] }
  m }
cpm <- t(t(as.matrix(Mc)) / colSums(Mc)) * 1e6
set.seed(20261207); Xarr <- log2(20 + 0.5 * cpm^0.8) + matrix(rnorm(length(cpm), 0, 0.15), nrow(cpm))
bulk <- list(counts = merge_case(t(as.matrix(Mc))), array_like = merge_case(t(2^Xarr)))
TYPES <- c("B", "DC", "Endothelial", "Fibroblast", "Macrophage_Mono", "Mast", "NK", "Neutrophil", "Pericyte", "Plasma", "SMC", "T")
prep_ref <- function(sc, lab, st = NULL) { sc <- merge_case(sc)
  f <- cleanup.genes(input = sc, input.type = "count.matrix", species = "hs", gene.group = c("Rb", "Mrp", "other_Rb", "chrM", "MALAT1", "chrX", "chrY"), exp.cells = 5)
  pc <- select.gene.type(f, gene.type = "protein_coding")
  if (is.null(st)) st <- get.exp.stat(sc.dat = pc, cell.type.labels = lab, cell.state.labels = lab, pseudo.count = 0.1, cell.count.cutoff = 50, n.cores = NC)
  select.marker(sc.dat = pc, stat = st, pval.max = 0.01, lfc.min = 0.1) }
run <- function(ref, lab, mix) { pr <- new.prism(reference = ref, mixture = mix, input.type = "count.matrix", cell.type.labels = lab, cell.state.labels = lab,
    key = NULL, outlier.cut = 0.01, outlier.fraction = 0.1)
  bp <- run.prism(prism = pr, n.cores = NC); th <- get.fraction(bp = bp, which.theta = "final", state.or.type = "type")
  list(theta = th[, TYPES], n_genes = ncol(pr@mixture)) }
res <- list(); logf <- file.path(D, "logs/p2_39c_bayesprism.log")
for (Dh in c("GSE155468", "GSE166676", "GSE224587", "GSE237230")) {
  f_out <- file.path(MX, paste0("bp_LODO_", Dh, ".rds")); if (file.exists(f_out)) { res[[Dh]] <- readRDS(f_out); next }
  sc <- as(readMM(file.path(MX, paste0("bp_ref_LODO_", Dh, ".mtx"))), "CsparseMatrix"); mt <- fread(file.path(MX, paste0("bp_ref_LODO_", Dh, "_meta.csv")))
  sc <- as.matrix(sc); dimnames(sc) <- list(paste0("c", seq_len(nrow(sc))), genes); t0 <- Sys.time()
  ref <- prep_ref(sc, mt$celltype); ix <- truth$heldout_dataset == Dh
  out <- lapply(bulk, function(b) run(ref, mt$celltype, b[ix, , drop = FALSE])); out$n_ref_markers <- ncol(ref)
  saveRDS(out, f_out); res[[Dh]] <- out
  cat(Dh, "markers", ncol(ref), "min", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n", file = logf, append = TRUE) }
f_full <- file.path(MX, "bp_fullref_counts.rds")
if (!file.exists(f_full)) { RD <- file.path(D, "processed/scrna/bayesprism_ref"); sc <- as.matrix(as(readMM(file.path(RD, "ref_counts_cells_x_genes.mtx")), "CsparseMatrix"))
  mt <- fread(file.path(RD, "ref_cells_meta.csv")); dimnames(sc) <- list(mt$cell, readLines(file.path(RD, "ref_genes.txt")))
  st <- readRDS(file.path(D, "processed/audit/bayesprism/exp_stat.rds")); ref <- prep_ref(sc, mt$celltype, st)
  out <- run(ref, mt$celltype, bulk$counts); out$n_ref_markers <- ncol(ref); saveRDS(out, f_full)
  cat("full reference markers", ncol(ref), "\n", file = logf, append = TRUE) }
th <- rbindlist(c(lapply(names(res), function(Dh) rbindlist(lapply(c("counts", "array_like"), function(sc) data.table(method = "bayesprism", reference = "LODO", scale = sc, mixture = rownames(res[[Dh]][[sc]]$theta), res[[Dh]][[sc]]$theta)))),
  list({ o <- readRDS(f_full); data.table(method = "bayesprism", reference = "full_in_sample", scale = "counts", mixture = rownames(o$theta), o$theta) })))
fwrite(th, file.path(MX, "analysis07_bayesprism_estimates.csv")); cat("done", nrow(th), "\n")
