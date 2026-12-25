# 43b_followup2_pairfix_sexlabels.R — Phase 2, second follow-up, corrections found while running 43:
# (1) GSE205071 GEO title typo ("patient 14_010baortic wall", GSM6204811) broke the parsed patient ID, so patient 14_010's
#     low-stress sample was unpaired: the paired analysis used 11 (not 12) pairs. Variant excl_15_007_fix14010 corrects the
#     pairing (11 complete pairs after excluding 15_007; 10 without the fix). The unpaired task does not use patient IDs.
# (2) analysis15(ii) omitted recorded sex in GSE205071 (6 F / 18 M) and in the GSE155468 scRNA donors (6 F / 5 M); both are
#     evaluated here with qc_sex_concordance (GSE155468 on per-sample pseudobulk log2 CPM) plus label-swap simulation.
suppressPackageStartupMessages({ library(data.table) })
.libPaths(c(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/Rlib_sigcalib"), .libPaths())); library(sigcalib)
print(packageVersion("sigcalib"))
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
OUT <- file.path(D, "processed/audit/phase2"); coh <- readRDS(file.path(OUT, "cohorts_primary_publication.rds"))
sa <- fread(file.path(D, "meta/signature_atlas_full.csv"))[eligible == "yes"]
gl <- fread(file.path(D, "meta/signature_genes_long.csv"))[stage == "final" & hgnc_symbol != "" & hgnc_mapping != "ambiguous_alias"]
sigl <- lapply(split(gl, gl$pmid), function(d) unique(d$hgnc_symbol)); ids_used <- unique(as.character(fread(file.path(D, "processed/audit/audit_primary_loco.csv"))$sig_id))
s <- readRDS(file.path(P, "GSE205071.rds")); s$expr <- harmonize_symbols(s$expr); ph <- s$pheno
ph$patient_fixed <- sub("^patient (\\d+_\\d+).*$", "\\1", ph$patient)
keep <- ph$patient_fixed != "15_007"; t3 <- finish_cohort(list(X = s$expr[, keep], y = as.integer(ph$subgroup[keep] == "high_wall_stress"), pair = ph$patient_fixed[keep]))
cat("fixed variant: samples", ncol(t3$X), " complete pairs", sum(tapply(t3$y, t3$pair, function(v) all(c(0, 1) %in% v))), "\n")
pid3 <- t3$pair; pool3 <- split(names(t3$decile), t3$decile)
paired_stat <- function(up, dn) { sc <- score_set(t3$R, up, dn); if (all(is.na(sc))) return(NA)
  dd <- tapply(seq_along(sc), pid3, function(ix) { h <- ix[t3$y[ix] == 1]; l <- ix[t3$y[ix] == 0]; if (length(h) && length(l)) mean(sc[h]) - mean(sc[l]) else NA }); mean(dd > 0, na.rm = TRUE) }
set.seed(7)
pr <- rbindlist(lapply(names(sigl)[names(sigl) %in% ids_used], function(pm) { g <- intersect(sigl[[pm]], rownames(t3$R)); if (!length(g)) return(NULL)
  d <- learn_direction(g, coh, names(coh)); obs <- paired_stat(g[d > 0], g[d < 0])
  nul <- replicate(500, { rg <- unique(vapply(t3$decile[g], function(x) sample(pool3[[as.character(x)]], 1), "")); dr <- learn_direction(rg, coh, names(coh)); paired_stat(rg[dr > 0], rg[dr < 0]) })
  data.table(variant = "excl_15_007_fix14010", sig_id = pm, frac_pairs_higher = obs, null_q95 = quantile(nul, .95, na.rm = TRUE), pct = mean(nul < obs, na.rm = TRUE),
             p_emp = (1 + sum(nul >= obs, na.rm = TRUE)) / (sum(!is.na(nul)) + 1)) }))
pr[, fdr := p.adjust(p_emp, "BH")]; fwrite(pr, file.path(OUT, "followup2_wallstress_paired_fix14010.csv"))
print(pr[, .(n = .N, complete_pairs = sum(tapply(t3$y, t3$pair, function(v) all(c(0, 1) %in% v))), median_frac_higher = median(frac_pairs_higher, na.rm = TRUE), exceed_q95 = sum(frac_pairs_higher > null_q95, na.rm = TRUE),
             expected = round(.N * .05, 1), fdr_lt_0.10 = sum(fdr < .10), min_fdr = min(fdr), min_p = min(p_emp))])
## sex labels
pr0 <- readRDS(file.path(D, "meta/pheno_raw.rds"))
r205 <- pr0[["GSE205071_series_matrix.txt.gz"]]; sx <- tolower(sub("Sex: ", "", r205$characteristics_ch1)); names(sx) <- r205$geo_accession
X <- s$expr[complete.cases(s$expr), ]; X <- X[, apply(X, 2, var) > 0]; lab <- sx[colnames(X)]
q1 <- qc_sex_concordance(X, lab)
r155 <- pr0[["GSE155468_series_matrix.txt.gz"]]; g155 <- tolower(sub("gender: ", "", r155$characteristics_ch1.1)); names(g155) <- r155$geo_accession
pb <- as.matrix(fread(file.path(OUT, "analysis15/GSE155468_pseudobulk_log2cpm.csv.gz")), rownames = 1); lab2 <- g155[sub("_.*$", "", colnames(pb))]
q2 <- qc_sex_concordance(pb, lab2)
res <- rbind(data.table(cohort = "GSE205071", q1), data.table(cohort = "GSE155468_scRNA_pseudobulk", q2), fill = TRUE)
res[, recorded := c(lab, lab2)]; fwrite(res, file.path(OUT, "followup2_sex_qc_recorded_labels.csv"))
print(res[, .(n = .N, concordant = sum(concordant, na.rm = TRUE), discordant = sum(!concordant, na.rm = TRUE), xist_present = !all(is.na(XIST_pct))), by = cohort])
print(res[concordant == FALSE | is.na(concordant), .(cohort, sample, chrY_pct = round(chrY_pct, 3), XIST_pct = round(XIST_pct, 3), predicted, recorded)])
cat("XIST-chrY cor: GSE205071", round(attr(q1, "xist_chrY_cor"), 3), " GSE155468", round(attr(q2, "xist_chrY_cor"), 3), "\n")
swap <- function(Xm, truth, R = 1000) { pred <- qc_sex_concordance(Xm)$predicted; n <- length(truth)
  rbindlist(lapply(1:4, function(k) { m <- t(replicate(R, { sw <- sample.int(n, k); l <- truth; l[sw] <- ifelse(l[sw] == "male", "female", "male"); d <- l != pred; c(mean(d[sw]), mean(d[-sw])) }))
    data.table(k_swapped = k, sensitivity = mean(m[, 1]), false_flag_rate = mean(m[, 2])) })) }
set.seed(11); sw <- rbind(cbind(cohort = "GSE205071", n = ncol(X), swap(X, lab)), cbind(cohort = "GSE155468_scRNA_pseudobulk", n = ncol(pb), swap(pb, lab2)))
fwrite(sw, file.path(OUT, "followup2_sex_label_swap_recorded.csv")); print(sw[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
