# 30b_null_matrices_B20000.R — Secondary analysis. finer-resolution matched nulls (B = 20000) in the two informative
# cohorts only, so that empirical p-values (min 1/20001) do not structurally prevent BH-FDR control over 102 tests.
suppressPackageStartupMessages({ library(data.table); library(parallel) })
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
OUT <- file.path(D, "processed/audit/phase2"); coh <- readRDS(file.path(OUT, "cohorts_primary_publication.rds"))
sa <- fread(file.path(D, "meta/signature_atlas_full.csv"))[eligible == "yes"]
gl <- fread(file.path(D, "meta/signature_genes_long.csv"))[stage == "final" & hgnc_symbol != "" & hgnc_mapping != "ambiguous_alias"]
sigs <- split(gl, gl$pmid); sigs <- sigs[names(sigs) %in% as.character(sa$pmid)]
INF <- c("GSE57691", "GSE232911"); B <- 20000L
nul_inf <- function(genes, seed) { set.seed(seed); out <- matrix(NA_real_, B, length(coh), dimnames = list(NULL, names(coh)))
  for (h in INF) { c <- coh[[h]]; present <- intersect(genes, rownames(c$R)); if (length(present) < max(1, ceiling(0.5 * length(genes)))) next
    pool <- split(names(c$decile), c$decile); dec <- c$decile[present]; train <- setdiff(names(coh), h)
    for (b in seq_len(B)) { rg <- unique(vapply(dec, function(d) sample(pool[[as.character(d)]], 1), "")); dir <- learn_direction(rg, coh, train); dir[is.na(dir)] <- 0
      out[b, h] <- auc_of(score_set(c$R, rg[dir > 0], rg[dir < 0]), c$y) } }
  out }
t0 <- Sys.time()
res <- mclapply(names(sigs), function(pm) { g <- unique(sigs[[pm]]$hgnc_symbol); list(pm = pm, obs = loco_eval(g, coh), nul = nul_inf(g, 777000L + as.integer(pm) %% 100000L)) }, mc.cores = as.integer(Sys.getenv("NCORES", "1")), mc.preschedule = FALSE)
names(res) <- names(sigs); saveRDS(res, file.path(OUT, "null_matrices_B20000_informative.rds")); cat("elapsed", format(Sys.time() - t0), "\n")
