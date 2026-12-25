# 43_followup2_wallstress_balance_exposure.R — Phase 2, second follow-up.
# (a) GSE205071 wall-stress tasks re-run (i) as originally specified (reproduction check) and (ii) EXCLUDING patient
#     15_007 (GSM6204818 is a constant column; its pair removed). Unpaired: eval_task() (03 engine; B = 1000, seed =
#     pmid %% 1e5, directions from the 6 primary cohorts). Paired: 06_summarize_audit.R §5 exactly (fraction of patients
#     with higher score in the high-stress sample; 500 matched nulls; set.seed(7) once, signatures in the same order).
#     Added: empirical p = (1 + #null >= obs)/(B + 1) and BH-FDR (the original paired analysis reported none).
# (b) Composition balance: unfitted AUCs with pre-specified direction for stromal (SMC + fibroblast + pericyte +
#     endothelial; low in AAA), immune (8 types; high in AAA) and stromal - immune (low in AAA), NNLS and BayesPrism,
#     GSE57691 AAA vs donor and AAA vs AOD, GSE232911 patient level; DeLong 95% CIs.
# (c) Corpus exposure to the GSE98278 / GSE57691 re-deposit.
suppressPackageStartupMessages({ library(data.table); library(parallel); library(pROC) })
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
OUT <- file.path(D, "processed/audit/phase2"); coh <- readRDS(file.path(OUT, "cohorts_primary_publication.rds"))
sa <- fread(file.path(D, "meta/signature_atlas_full.csv"))[eligible == "yes"]
gl <- fread(file.path(D, "meta/signature_genes_long.csv"))[stage == "final" & hgnc_symbol != "" & hgnc_mapping != "ambiguous_alias"]
sigs <- split(gl, gl$pmid); sigs <- sigs[names(sigs) %in% as.character(sa$pmid)]
sigl <- lapply(sigs, function(d) unique(d$hgnc_symbol))
## ---- (a) ----
s <- readRDS(file.path(P, "GSE205071.rds")); s$expr <- harmonize_symbols(s$expr)
mk_task <- function(keep) { ph <- s$pheno[keep, ]; finish_cohort(list(X = s$expr[, keep], y = as.integer(ph$subgroup == "high_wall_stress"), pair = ph$patient)) }
tasks <- list(original = mk_task(rep(TRUE, ncol(s$expr))), excl_15_007 = mk_task(s$pheno$patient != "15_007"))
cat("samples:", sapply(tasks, function(t) ncol(t$X)), " patients:", sapply(tasks, function(t) length(unique(t$pair))), "\n")
cat("constant columns remaining:", sapply(tasks, function(t) sum(apply(t$X, 2, var) == 0)), "\n")
unp <- rbindlist(lapply(names(tasks), function(v) rbindlist(mclapply(names(sigs), function(pm) { g <- unique(sigs[[pm]]$hgnc_symbol)
  r <- eval_task(g, tasks[[v]], coh, B = 1000, seed = as.integer(pm) %% 100000L); if (is.null(r)) NULL else data.table(variant = v, sig_id = pm, r) }, mc.cores = as.integer(Sys.getenv("NCORES", "1")), mc.preschedule = FALSE))))
unp[, p_emp := (1 + round((1 - pct_vs_null) * 1000)) / 1001]   # pct_vs_null = mean(null < obs); ties counted as >= obs
unp[, fdr := p.adjust(p_emp, "BH"), by = variant]
old <- fread(file.path(D, "processed/audit/audit_within_aaa_tasks.csv"))[task == "high_vs_low_stress_GSE205071"]
chk <- merge(unp[variant == "original", .(sig_id = as.integer(sig_id), auc_new = auc, q95_new = null_q95)], old[, .(sig_id, auc, null_q95)], by = "sig_id")
cat("reproduction of stored unpaired results: n", nrow(chk), " max|dAUC|", max(abs(chk$auc_new - chk$auc)), " max|dq95|", max(abs(chk$q95_new - chk$null_q95)), "\n")
fwrite(unp, file.path(OUT, "followup2_wallstress_unpaired.csv"))
su <- unp[, .(n = .N, auc_median = median(auc, na.rm = TRUE), null_median = median(null_median, na.rm = TRUE), exceed_q95 = sum(auc > null_q95, na.rm = TRUE),
              expected_exceed = round(.N * 0.05, 1), below_q05 = sum(pct_vs_null < 0.05, na.rm = TRUE), fdr_lt_0.10 = sum(fdr < 0.10, na.rm = TRUE), fdr_lt_0.05 = sum(fdr < 0.05, na.rm = TRUE), min_fdr = min(fdr, na.rm = TRUE)), by = variant]
print(su[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
paired_run <- function(t3) { pid3 <- t3$pair; pool3 <- split(names(t3$decile), t3$decile)
  paired_stat <- function(up, dn) { sc <- score_set(t3$R, up, dn); if (all(is.na(sc))) return(NA)
    dd <- tapply(seq_along(sc), pid3, function(ix) { h <- ix[t3$y[ix] == 1]; l <- ix[t3$y[ix] == 0]; if (length(h) && length(l)) mean(sc[h]) - mean(sc[l]) else NA }); mean(dd > 0, na.rm = TRUE) }
  set.seed(7)
  rbindlist(lapply(names(sigl)[names(sigl) %in% unique(as.character(fread(file.path(D, "processed/audit/audit_primary_loco.csv"))$sig_id))], function(pm) {
    g <- intersect(sigl[[pm]], rownames(t3$R)); if (!length(g)) return(NULL)
    d <- learn_direction(g, coh, names(coh)); obs <- paired_stat(g[d > 0], g[d < 0])
    nul <- replicate(500, { rg <- unique(vapply(t3$decile[g], function(x) sample(pool3[[as.character(x)]], 1), "")); dr <- learn_direction(rg, coh, names(coh)); paired_stat(rg[dr > 0], rg[dr < 0]) })
    data.table(sig_id = pm, frac_pairs_higher = obs, null_q95 = quantile(nul, .95, na.rm = TRUE), pct = mean(nul < obs, na.rm = TRUE),
               p_emp = (1 + sum(nul >= obs, na.rm = TRUE)) / (sum(!is.na(nul)) + 1)) })) }
pr <- rbindlist(lapply(names(tasks), function(v) cbind(variant = v, paired_run(tasks[[v]]))))
pr[, fdr := p.adjust(p_emp, "BH"), by = variant]
oldp <- fread(file.path(D, "processed/audit/audit_paired_wallstress.csv"))
chkp <- merge(pr[variant == "original", .(sig_id = as.integer(sig_id), f_new = frac_pairs_higher, q_new = null_q95)], oldp[, .(sig_id, frac_pairs_higher, null_q95)], by = "sig_id")
cat("reproduction of stored paired results: n", nrow(chkp), " max|dfrac|", max(abs(chkp$f_new - chkp$frac_pairs_higher), na.rm = TRUE), " max|dq95|", max(abs(chkp$q_new - chkp$null_q95), na.rm = TRUE), "\n")
fwrite(pr, file.path(OUT, "followup2_wallstress_paired.csv"))
sp <- pr[, .(n = .N, complete_pairs = if (variant[1] == "original") 11L else 10L,   # parsed IDs; 14_010 unpaired by a GEO title typo (see 43b) median_frac_higher = median(frac_pairs_higher, na.rm = TRUE), exceed_q95 = sum(frac_pairs_higher > null_q95, na.rm = TRUE),
             expected_exceed = round(.N * 0.05, 1), fdr_lt_0.10 = sum(fdr < 0.10, na.rm = TRUE), min_fdr = min(fdr, na.rm = TRUE), min_p = min(p_emp, na.rm = TRUE)), by = variant]
print(sp[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
fwrite(rbind(cbind(analysis = "unpaired_eval_task", su), cbind(analysis = "paired_within_patient", sp), fill = TRUE), file.path(OUT, "followup2_wallstress_summary.csv"))
## ---- (b) ----
props <- list(nnls = fread(file.path(P, "deconv_nnls_props.csv")), bayesprism = fread(file.path(D, "processed/audit/deconv_bayesprism_props.csv")))
s232 <- readRDS(file.path(P, "GSE232911.rds"))
ci_auc <- function(score, y) { r <- suppressMessages(roc(y, score, direction = "<", levels = c(0, 1))); ci <- suppressMessages(ci.auc(r, method = "delong")); c(auc = as.numeric(ci[2]), ci_lo = as.numeric(ci[1]), ci_hi = as.numeric(ci[3])) }
sig_med <- c(GSE57691_AAA_vs_donor = 0.819, GSE232911_AAA_vs_donor = 0.874,
             GSE57691_AAA_vs_AOD = median(fread(file.path(OUT, "analysis06_signatures_aaa_vs_aod.csv"))[task == "AAA_vs_AOD" & external == TRUE]$auc))
bal <- rbindlist(lapply(names(props), function(m) { p <- copy(props[[m]]); p[, stromal := SMC + Fibroblast + Pericyte + Endothelial]; p[, immune := Macrophage_Mono + T + B + Plasma + NK + DC + Neutrophil + Mast]
  pid <- s232$pheno$patient[match(p[cohort == "GSE232911"]$sample, s232$pheno$sample)]
  tk <- list(GSE57691_AAA_vs_donor = p[cohort == "GSE57691" & group %in% c("AAA", "Control")][, y := as.integer(group == "AAA")],
             GSE57691_AAA_vs_AOD = p[cohort == "GSE57691" & group %in% c("AAA", "AOD")][, y := as.integer(group == "AAA")],
             GSE232911_AAA_vs_donor = p[cohort == "GSE232911"][, patient := pid][, .(stromal = mean(stromal), immune = mean(immune), SMC = mean(SMC), y = as.integer(all(group == "AAA"))), by = patient])
  rbindlist(lapply(names(tk), function(t) { d <- tk[[t]]
    rbindlist(list(data.table(predictor = "low_stromal", t(ci_auc(-d$stromal, d$y))), data.table(predictor = "high_immune", t(ci_auc(d$immune, d$y))),
                   data.table(predictor = "low_stromal_minus_immune", t(ci_auc(-(d$stromal - d$immune), d$y))), data.table(predictor = "low_SMC (reference)", t(ci_auc(-d$SMC, d$y)))))[
      , `:=`(method = m, task = t, n_case = sum(d$y), n_ctrl = sum(d$y == 0), median_external_signature_auc = sig_med[[t]], max_abs_stromal_plus_immune_minus_1 = max(abs(d$stromal + d$immune - 1)))] })) }))
setcolorder(bal, c("method", "task", "n_case", "n_ctrl", "predictor", "auc", "ci_lo", "ci_hi", "median_external_signature_auc"))
fwrite(bal, file.path(OUT, "composition_balance_auc.csv")); print(bal[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
## ---- (c) ----
g_of <- function(x) unique(regmatches(x, gregexpr("GSE[0-9]+", x))[[1]])
rep17 <- fread(file.path(D, "processed/audit/replicating_signatures.csv"))$pmid
ex <- sa[, .(pmid, year, journal, title, training_datasets, validation_datasets, provisional_abstract_only)]
ex[, tr := lapply(training_datasets, g_of)][, va := lapply(validation_datasets, g_of)]
ex[, `:=`(uses_57691 = mapply(function(a, b) "GSE57691" %in% c(a, b), tr, va), uses_98278 = mapply(function(a, b) "GSE98278" %in% c(a, b), tr, va),
          train57691_val98278 = mapply(function(a, b) "GSE57691" %in% a && "GSE98278" %in% b, tr, va), train98278_val57691 = mapply(function(a, b) "GSE98278" %in% a && "GSE57691" %in% b, tr, va),
          both_in_training = mapply(function(a, b) all(c("GSE57691", "GSE98278") %in% a), tr, va))]
ex[, uses_both := uses_57691 & uses_98278][, train_one_validate_other := train57691_val98278 | train98278_val57691][, in_17_replicators := pmid %in% rep17]
out <- ex[uses_both == TRUE, .(pmid, year, journal, uses_both, both_in_training, train57691_val98278, train98278_val57691, train_one_validate_other, in_17_replicators,
                               provisional_abstract_only, training_datasets, validation_datasets, title)][order(-train_one_validate_other, pmid)]
fwrite(out, file.path(OUT, "gse98278_57691_exposure.csv"))
cat("\neligible papers:", nrow(ex), "| use GSE57691:", sum(ex$uses_57691), "| use GSE98278:", sum(ex$uses_98278), "| use both:", sum(ex$uses_both),
    "| both in training:", sum(ex$both_in_training), "| train 57691 -> validate 98278:", sum(ex$train57691_val98278), "| train 98278 -> validate 57691:", sum(ex$train98278_val57691),
    "| train one/validate other:", sum(ex$train_one_validate_other), "| of these in the 17 replicators:", sum(ex$train_one_validate_other & ex$in_17_replicators), "\n")
cat("PMIDs using both:", paste(out$pmid, collapse = ","), "\n"); cat("PMIDs train/validate split:", paste(out[train_one_validate_other == TRUE]$pmid, collapse = ","), "\n")
