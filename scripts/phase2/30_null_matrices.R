# 30_null_matrices.R — Secondary analysis. regenerate the engine's matched-null AUC matrices with the original seeds
# (seed = pmid %% 100000, B = 1000) and SAVE them (the publication run kept only q95/median/pct). Also checks that the
# regenerated nulls reproduce the stored null_q95 / pct_vs_null exactly.
suppressPackageStartupMessages({ library(data.table); library(parallel) })
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
OUT <- file.path(D, "processed/audit/phase2"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
sa <- fread(file.path(D, "meta/signature_atlas_full.csv"))[eligible == "yes"]
gl <- fread(file.path(D, "meta/signature_genes_long.csv"))[stage == "final" & hgnc_symbol != "" & hgnc_mapping != "ambiguous_alias"]
sigs <- split(gl, gl$pmid); sigs <- sigs[names(sigs) %in% as.character(sa$pmid)]
coh <- load_primary(); saveRDS(coh, file.path(OUT, "cohorts_primary_publication.rds"))
t0 <- Sys.time()
res <- mclapply(names(sigs), function(pm) { g <- unique(sigs[[pm]]$hgnc_symbol); seed <- as.integer(pm) %% 100000L
  list(pm = pm, obs = loco_eval(g, coh), nul = null_eval(g, coh, B = 1000, seed = seed)) }, mc.cores = as.integer(Sys.getenv("NCORES", "1")), mc.preschedule = FALSE)
names(res) <- names(sigs)
saveRDS(res, file.path(OUT, "null_matrices_B1000.rds"))
old <- fread(file.path(D, "processed/audit/audit_primary_loco.csv"))
chk <- rbindlist(lapply(res, function(r) data.table(sig_id = as.integer(r$pm), heldout = r$obs$heldout, auc_new = r$obs$auc,
  q95_new = apply(r$nul, 2, quantile, 0.95, na.rm = TRUE)[r$obs$heldout],
  pct_new = sapply(seq_len(nrow(r$obs)), function(i) if (is.na(r$obs$auc[i])) NA else mean(r$nul[, r$obs$heldout[i]] < r$obs$auc[i], na.rm = TRUE)))))
m <- merge(chk, old[, .(sig_id, heldout, auc, null_q95, pct_vs_null)], by = c("sig_id", "heldout"))
cat("rows", nrow(m), "max|dAUC|", max(abs(m$auc_new - m$auc), na.rm = TRUE), "max|dq95|", max(abs(m$q95_new - m$null_q95), na.rm = TRUE),
    "max|dpct|", max(abs(m$pct_new - m$pct_vs_null), na.rm = TRUE), "elapsed", format(Sys.time() - t0), "\n")
fwrite(m, file.path(OUT, "null_regeneration_check.csv"))
