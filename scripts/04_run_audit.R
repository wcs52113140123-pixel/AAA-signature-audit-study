# 04_run_audit.R — full audit of published AAA signatures (primary LOCO + within-AAA tasks)
suppressPackageStartupMessages({ library(data.table); library(parallel) })
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
D <- paste0(Sys.getenv("AAA_AUDIT_ROOT","."),""); OUT <- Sys.getenv("AUDIT_OUT", file.path(D, "processed/audit")); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
B <- as.integer(Sys.getenv("AUDIT_B", "1000")); NC <- as.integer(Sys.getenv("AUDIT_CORES", "48"))
sa <- fread(file.path(D, "meta/signature_atlas_full.csv"))[eligible == "yes"]
gl <- fread(file.path(D, "meta/signature_genes_long.csv"))[stage == "final" & hgnc_symbol != "" & hgnc_mapping != "ambiguous_alias"]
sigs <- split(gl, gl$pmid)
sigs <- sigs[names(sigs) %in% as.character(sa$pmid)]
cat("signatures:", length(sigs), " B =", B, " cores =", NC, "\n")
coh <- load_primary(); sec <- load_secondary()
cat("primary cohorts:", paste(names(coh), collapse = ","), "\n")
disc_of <- function(pm) { r <- sa[pmid == as.integer(pm)]; unique(regmatches(r$training_datasets, gregexpr("GSE[0-9]+", r$training_datasets))[[1]]) }
run_one <- function(pm) {
  g <- unique(sigs[[pm]]$hgnc_symbol); seed <- as.integer(pm) %% 100000L
  prim <- audit_signature(pm, g, coh, discovery = disc_of(pm), B = B, seed = seed)
  # sensitivity: author-stated directions when every gene has a stated direction
  dd <- sigs[[pm]][!duplicated(hgnc_symbol)]; stated <- all(dd$direction %in% c("up", "down"))
  if (stated) { gd <- setNames(ifelse(dd$direction == "up", 1, -1), dd$hgnc_symbol); s2 <- loco_eval(g, coh, given_dir = gd); prim$auc_stated_dir <- s2$auc[match(prim$heldout, s2$heldout)] } else prim$auc_stated_dir <- NA_real_
  tk <- rbindlist(lapply(names(sec), function(t) { r <- eval_task(g, sec[[t]], coh, B = B, seed = seed); if (is.null(r)) NULL else cbind(sig_id = pm, task = t, r) }))
  list(primary = prim, tasks = tk)
}
t0 <- Sys.time()
res <- mclapply(names(sigs), function(pm) tryCatch(run_one(pm), error = function(e) list(error = conditionMessage(e), pm = pm)), mc.cores = NC, mc.preschedule = FALSE)
err <- Filter(function(x) !is.null(x$error), res); if (length(err)) print(err[1:min(5, length(err))])
ok <- Filter(function(x) is.null(x$error), res)
prim <- rbindlist(lapply(ok, `[[`, "primary"), fill = TRUE); tasks <- rbindlist(lapply(ok, `[[`, "tasks"), fill = TRUE)
fwrite(prim, file.path(OUT, "audit_primary_loco.csv")); fwrite(tasks, file.path(OUT, "audit_within_aaa_tasks.csv"))
# cohort-level null summary (informativeness)
inf <- prim[, .(null_q95_median = median(null_q95, na.rm = TRUE), null_median_median = median(null_median, na.rm = TRUE)), by = heldout]
fwrite(inf, file.path(OUT, "cohort_null_informativeness.csv"))
cat("done:", length(ok), "ok,", length(err), "errors; elapsed", format(Sys.time() - t0), "\n")
