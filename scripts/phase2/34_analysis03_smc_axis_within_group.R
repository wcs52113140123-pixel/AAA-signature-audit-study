# 34_analysis03_smc_axis_within_group.R — Secondary analysis. does alignment with the SMC axis *within* groups predict
# held-out AUC? External evaluations only. NNLS and BayesPrism. Published signatures vs 20 matched random sets
# each. Models: AUC ~ |rho| * type with signature-clustered bootstrap CIs; rho computed (i) all samples (original
# definition), (ii) within AAA only, (iii) within controls only. Repeated after removing deconvolution marker genes
# (NNLS: 06 marker list; BayesPrism: reference_genes_used.txt) from signatures and random pools.
# Also: AUC of the score after residualising on SMC fraction (score ~ SMC, all samples).
suppressPackageStartupMessages({ library(data.table); library(parallel) })
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
OUT <- file.path(D, "processed/audit/phase2"); coh <- readRDS(file.path(OUT, "cohorts_primary_publication.rds")); RNGkind("L'Ecuyer-CMRG"); set.seed(34)
sa <- fread(file.path(D, "meta/signature_atlas_full.csv"))[eligible == "yes"]
gl <- fread(file.path(D, "meta/signature_genes_long.csv"))[stage == "final" & hgnc_symbol != "" & hgnc_mapping != "ambiguous_alias"]
sigs <- lapply(split(gl, gl$pmid), function(d) unique(d$hgnc_symbol)); sigs <- sigs[names(sigs) %in% as.character(sa$pmid)]
disc_of <- function(pm) { r <- sa[pmid == as.integer(pm)]; unique(regmatches(r$training_datasets, gregexpr("GSE[0-9]+", r$training_datasets))[[1]]) }
# marker lists
ref <- as.matrix(fread(file.path(P, "scrna/celltype_reference.csv")), rownames = 1); lr <- log2(ref + 1)
mk_nnls <- unique(unlist(lapply(colnames(lr), function(ct) { others <- apply(lr[, setdiff(colnames(lr), ct), drop = FALSE], 1, max)
  fc <- lr[, ct] - others; g <- names(sort(fc[fc > 1 & ref[, ct] > 20], decreasing = TRUE)); head(g, 50) })))
mk_bp <- readLines(file.path(D, "processed/audit/bayesprism/reference_genes_used.txt"))
cat("markers: nnls", length(mk_nnls), " bayesprism", length(mk_bp), "\n")
INF <- c("GSE57691", "GSE232911"); NR <- 20
props <- list(nnls = fread(file.path(P, "deconv_nnls_props.csv")), bayesprism = fread(file.path(D, "processed/audit/deconv_bayesprism_props.csv")))
s232 <- readRDS(file.path(P, "GSE232911.rds"))
smc_of <- function(pr) { pid <- s232$pheno$patient[match(pr[cohort == "GSE232911"]$sample, s232$pheno$sample)]
  list(GSE57691 = setNames(pr[cohort == "GSE57691"]$SMC, pr[cohort == "GSE57691"]$sample),
       GSE232911 = pr[cohort == "GSE232911"][, patient := pid][, .(SMC = mean(SMC)), by = patient][, setNames(SMC, patient)]) }
SMC <- lapply(props, smc_of)
one <- function(g, h, meth, type, id, sig) { R <- coh[[h]]$R; y <- coh[[h]]$y; g <- intersect(g, rownames(R)); if (!length(g)) return(NULL)
  d <- learn_direction(g, coh, setdiff(names(coh), h)); d[is.na(d)] <- 0; sc <- score_set(R, g[d > 0], g[d < 0]); if (all(is.na(sc))) return(NULL)
  s <- SMC[[meth]][[h]][colnames(R)]; rs <- resid(lm(sc ~ s))
  data.table(method = meth, heldout = h, type = type, id = id, sig_id = sig, n_genes = length(g), auc = auc_of(sc, y),
             rho_all = suppressWarnings(cor(sc, s, method = "spearman")), rho_AAA = suppressWarnings(cor(sc[y == 1], s[y == 1], method = "spearman")),
             rho_ctrl = suppressWarnings(cor(sc[y == 0], s[y == 0], method = "spearman")), auc_resid_smc = auc_of(rs, y)) }
run_sig <- function(pm) { out <- list(); ext <- setdiff(INF, disc_of(pm))
  for (h in ext) { pres <- intersect(sigs[[pm]], rownames(coh[[h]]$R)); if (length(pres) < max(1, ceiling(0.5 * length(sigs[[pm]])))) next
    for (mr in c("none", "markers_removed")) for (meth in names(props)) {
      mk <- if (meth == "nnls") mk_nnls else mk_bp; g <- if (mr == "none") pres else setdiff(pres, mk); if (!length(g)) next
      univ <- if (mr == "none") names(coh[[h]]$decile) else setdiff(names(coh[[h]]$decile), mk); dec <- coh[[h]]$decile[univ]; pool <- split(names(dec), dec)
      r1 <- one(g, h, meth, "published", pm, pm); if (is.null(r1)) next; r1[, marker_removal := mr]; out[[length(out) + 1]] <- r1
      for (b in seq_len(NR)) { rg <- unique(vapply(coh[[h]]$decile[g], function(k) sample(pool[[as.character(k)]], 1), ""))
        rr <- one(rg, h, meth, "random_matched", paste0(pm, "_r", b), pm); if (!is.null(rr)) { rr[, marker_removal := mr]; out[[length(out) + 1]] <- rr } } } }
  rbindlist(out) }
t0 <- Sys.time(); res <- rbindlist(mclapply(names(sigs), run_sig, mc.cores = as.integer(Sys.getenv("NCORES", "1")), mc.preschedule = FALSE)); cat("scored", nrow(res), "in", format(Sys.time() - t0), "\n")
fwrite(res, file.path(OUT, "analysis03_smc_axis_within_group_scores.csv"))
## models with signature-clustered bootstrap
fitm <- function(d, rv) { d <- d[is.finite(get(rv))]; d[, x := abs(get(rv))]; d[, pub := as.integer(type == "published")]
  m <- lm(auc ~ x * pub, d); cf <- coef(m)
  r2p <- summary(lm(auc ~ x, d[pub == 1]))$r.squared; r2r <- summary(lm(auc ~ x, d[pub == 0]))$r.squared; r2a <- summary(lm(auc ~ x, d))$r.squared
  c(slope_random = unname(cf["x"]), slope_published = unname(cf["x"] + cf["x:pub"]), interaction = unname(cf["x:pub"]), offset_published = unname(cf["pub"]),
    r2_pooled = r2a, r2_published = r2p, r2_random = r2r,
    spearman_published = suppressWarnings(cor(d[pub == 1]$auc, d[pub == 1]$x, method = "spearman")), spearman_random = suppressWarnings(cor(d[pub == 0]$auc, d[pub == 0]$x, method = "spearman"))) }
BOOT <- 2000
grid <- CJ(method = names(props), heldout = c(INF, "pooled_2cohorts"), rho = c("rho_all", "rho_AAA", "rho_ctrl"), marker_removal = c("none", "markers_removed"))
mod <- rbindlist(mclapply(seq_len(nrow(grid)), function(i) { gi <- grid[i]
  d <- res[method == gi$method & marker_removal == gi$marker_removal & (heldout == gi$heldout | gi$heldout == "pooled_2cohorts")]
  if (gi$heldout == "pooled_2cohorts") { d <- copy(d); d[, auc := auc - mean(auc), by = heldout] }   # cohort-centred AUC
  est <- fitm(copy(d), gi$rho); ids <- unique(d$sig_id); set.seed(1000 + i)
  bt <- t(replicate(BOOT, { s <- sample(ids, replace = TRUE); dd <- rbindlist(lapply(seq_along(s), function(j) d[sig_id == s[j]][, clus := j])); fitm(dd, gi$rho) }))
  ci <- apply(bt, 2, quantile, c(.025, .975), na.rm = TRUE)
  data.table(gi, n_published = d[type == "published", .N], n_random = d[type == "random_matched", .N], n_signatures = length(ids),
             stat = names(est), estimate = est, ci_lo = ci[1, ], ci_hi = ci[2, ]) }, mc.cores = as.integer(Sys.getenv("NCORES", "1"))))
fwrite(mod, file.path(OUT, "analysis03_smc_axis_within_group_models.csv"))
w <- dcast(mod[stat %in% c("slope_published", "slope_random", "interaction", "r2_published", "r2_random")], method + heldout + rho + marker_removal ~ stat,
           value.var = "estimate")
print(w[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
desc <- res[, .(n = .N, median_auc = median(auc), median_auc_resid_smc = median(auc_resid_smc, na.rm = TRUE), median_abs_rho_all = median(abs(rho_all), na.rm = TRUE),
                median_abs_rho_AAA = median(abs(rho_AAA), na.rm = TRUE), median_abs_rho_ctrl = median(abs(rho_ctrl), na.rm = TRUE)), by = .(method, heldout, marker_removal, type)]
fwrite(desc, file.path(OUT, "analysis03_smc_axis_descriptives.csv")); print(desc[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
