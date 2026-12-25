# 39b_analysis07_nnls_mixtures.R — Secondary analysis. NNLS deconvolution (06_summarize_audit.R §7 exactly) of pseudo-bulk mixtures.
# References: (full) processed/scrna/celltype_reference.csv with its 580 markers (in-sample: includes mixture-source
# cells; optimistic); (LODO) pseudobulk-CPM reference from the 3 other datasets, markers re-derived with the same rule.
# Scales: counts (X = log2(CPM + 1), offset 1, as for the FPKM cohorts) and array_like (X = log2(20 + 0.5 CPM^0.8)
# + N(0, 0.15); offset 0, as for array cohorts; same seed as 39c).
suppressPackageStartupMessages({ library(data.table); library(nnls); library(Matrix) })
D <- paste0(Sys.getenv("AAA_AUDIT_ROOT","."),""); MX <- file.path(D, "processed/audit/phase2/analysis07_mixtures")
genes <- readLines(file.path(MX, "genes.txt")); truth <- fread(file.path(MX, "mixtures_truth.csv"))
Mc <- as(readMM(file.path(MX, "mixtures_counts_genes_x_mixtures.mtx")), "CsparseMatrix"); dimnames(Mc) <- list(genes, truth$mixture)
cpm <- t(t(as.matrix(Mc)) / colSums(Mc)) * 1e6
set.seed(20261207); Xarr <- log2(20 + 0.5 * cpm^0.8) + matrix(rnorm(length(cpm), 0, 0.15), nrow(cpm))
scales <- list(counts = list(X = log2(cpm + 1), off = 1), array_like = list(X = Xarr, off = 0))
markers_of <- function(ref) { lr <- log2(ref + 1); unique(unlist(lapply(colnames(lr), function(ct) { others <- apply(lr[, setdiff(colnames(lr), ct), drop = FALSE], 1, max)
  fc <- lr[, ct] - others; g <- names(sort(fc[fc > 1 & ref[, ct] > 20], decreasing = TRUE)); head(g, 50) }))) }
deconv <- function(X, ref, mk, off) { g <- intersect(mk, rownames(X)); B <- 2^X[g, , drop = FALSE] - off; B[B < 0] <- 0
  S <- ref[g, ]; S <- sweep(S, 2, colSums(S), "/") * 1e6; B <- sweep(B, 2, colSums(B), "/") * 1e6
  W <- t(apply(B, 2, function(b) { f <- nnls(S, b)$x; f / sum(f) })); colnames(W) <- colnames(S); attr(W, "n_markers") <- length(g); W }
full <- as.matrix(fread(file.path(D, "processed/scrna/celltype_reference.csv")), rownames = 1); mk_full <- markers_of(full)
cat("full-reference markers:", length(mk_full), "\n")
out <- list()
for (sc in names(scales)) { X <- scales[[sc]]$X
  W <- deconv(X, full, mk_full, scales[[sc]]$off); out[[length(out) + 1]] <- data.table(method = "nnls", reference = "full_in_sample", scale = sc, mixture = rownames(W), n_markers = attr(W, "n_markers"), W)
  for (Dh in unique(truth$heldout_dataset)) { ref <- as.matrix(fread(file.path(MX, paste0("nnls_ref_LODO_", Dh, ".csv.gz"))), rownames = 1); mk <- markers_of(ref)
    ix <- truth$heldout_dataset == Dh; W <- deconv(X[, ix, drop = FALSE], ref, mk, scales[[sc]]$off)
    out[[length(out) + 1]] <- data.table(method = "nnls", reference = "LODO", scale = sc, mixture = rownames(W), n_markers = attr(W, "n_markers"), W) } }
est <- rbindlist(out, fill = TRUE); fwrite(est, file.path(MX, "analysis07_nnls_estimates.csv")); print(est[, .(n = .N, markers = paste(unique(n_markers), collapse = "/")), by = .(reference, scale)])
