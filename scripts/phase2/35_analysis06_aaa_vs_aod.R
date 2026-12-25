# 35_analysis06_aaa_vs_aod.R — Secondary analysis. control-tissue confounding.
# (1) GSE57691 AAA vs AOD (atherosclerotic occlusive disease aorta, diseased non-aneurysmal control):
#     composition AUCs (SMC low, immune high, immune - SMC; NNLS and BayesPrism) with DeLong CIs, and all published
#     signatures with LOCO directions (learned on the other 5 primary cohorts, as for held-out GSE57691) vs matched
#     random gene sets (B = 1000, deciles taken in the AAA-vs-AOD matrix). Same for AAA vs organ-donor for reference.
# (2) DeLong CIs for composition baselines in both informative cohorts (AAA vs control).
# (3) Summary of the composition-plus-signature LRT table (processed/audit/audit_composition_incremental.csv).
suppressPackageStartupMessages({ library(data.table); library(parallel); library(pROC) })
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
OUT <- file.path(D, "processed/audit/phase2"); coh <- readRDS(file.path(OUT, "cohorts_primary_publication.rds"))
sa <- fread(file.path(D, "meta/signature_atlas_full.csv"))[eligible == "yes"]
gl <- fread(file.path(D, "meta/signature_genes_long.csv"))[stage == "final" & hgnc_symbol != "" & hgnc_mapping != "ambiguous_alias"]
sigs <- lapply(split(gl, gl$pmid), function(d) unique(d$hgnc_symbol)); sigs <- sigs[names(sigs) %in% as.character(sa$pmid)]
disc_of <- function(pm) { r <- sa[pmid == as.integer(pm)]; unique(regmatches(r$training_datasets, gregexpr("GSE[0-9]+", r$training_datasets))[[1]]) }
s <- readRDS(file.path(P, "GSE57691.rds")); s$expr <- harmonize_symbols(s$expr); k <- s$pheno$group %in% c("AAA", "AOD")
aod <- finish_cohort(list(X = s$expr[, k], y = as.integer(s$pheno$group[k] == "AAA")))
cat("AAA vs AOD: n AAA", sum(aod$y), " n AOD", sum(aod$y == 0), "\n")
coh2 <- coh; coh2$GSE57691 <- aod          # held-out task replaced; training cohorts unchanged (GSE57691 is never in its own training set)
## composition
props <- list(nnls = fread(file.path(P, "deconv_nnls_props.csv")), bayesprism = fread(file.path(D, "processed/audit/deconv_bayesprism_props.csv")))
s232 <- readRDS(file.path(P, "GSE232911.rds"))
ci_auc <- function(score, y) { r <- suppressMessages(roc(y, score, direction = "<", levels = c(0, 1))); ci <- suppressMessages(ci.auc(r, method = "delong")); c(auc = as.numeric(ci[2]), lo = as.numeric(ci[1]), hi = as.numeric(ci[3])) }
comp <- rbindlist(lapply(names(props), function(m) { pr <- props[[m]]
  tasks <- list(GSE57691_AAA_vs_AOD = pr[cohort == "GSE57691" & group %in% c("AAA", "AOD")][, y := as.integer(group == "AAA")],
                GSE57691_AAA_vs_donor = pr[cohort == "GSE57691" & group %in% c("AAA", "Control")][, y := as.integer(group == "AAA")],
                GSE57691_AOD_vs_donor = pr[cohort == "GSE57691" & group %in% c("AOD", "Control")][, y := as.integer(group == "AOD")])
  pid <- s232$pheno$patient[match(pr[cohort == "GSE232911"]$sample, s232$pheno$sample)]
  c232 <- pr[cohort == "GSE232911"][, patient := pid][, .(SMC = mean(SMC), immune = mean(immune), y = as.integer(all(group == "AAA"))), by = patient]
  tasks$GSE232911_AAA_vs_donor <- c232
  rbindlist(lapply(names(tasks), function(t) { d <- tasks[[t]]
    rbindlist(list(data.table(method = m, task = t, n_case = sum(d$y), n_ctrl = sum(d$y == 0), predictor = "low_SMC", t(ci_auc(-d$SMC, d$y))),
                   data.table(method = m, task = t, n_case = sum(d$y), n_ctrl = sum(d$y == 0), predictor = "high_immune", t(ci_auc(d$immune, d$y))),
                   data.table(method = m, task = t, n_case = sum(d$y), n_ctrl = sum(d$y == 0), predictor = "immune_minus_SMC", t(ci_auc(d$immune - d$SMC, d$y))),
                   data.table(method = m, task = t, n_case = sum(d$y), n_ctrl = sum(d$y == 0), predictor = "mean_SMC_case_minus_ctrl", auc = mean(d$SMC[d$y == 1]) - mean(d$SMC[d$y == 0]), lo = NA, hi = NA))) })) }))
fwrite(comp, file.path(OUT, "analysis06_composition_auc_delong.csv")); print(comp[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
## signatures vs matched nulls in AAA-vs-AOD and AAA-vs-donor (GSE57691 held out)
run <- function(pm) { g <- sigs[[pm]]; seed <- as.integer(pm) %% 100000L; ext <- !("GSE57691" %in% disc_of(pm))
  rbindlist(lapply(c("AAA_vs_AOD", "AAA_vs_donor"), function(task) { cc <- if (task == "AAA_vs_AOD") coh2 else coh; C <- cc$GSE57691
    pres <- intersect(g, rownames(C$R)); if (length(pres) < max(1, ceiling(0.5 * length(g)))) return(NULL)
    tr <- setdiff(names(cc), "GSE57691"); d <- learn_direction(pres, cc, tr); d[is.na(d)] <- 0; a <- auc_of(score_set(C$R, pres[d > 0], pres[d < 0]), C$y)
    set.seed(seed); pool <- split(names(C$decile), C$decile)
    nul <- replicate(1000, { rg <- unique(vapply(C$decile[pres], function(k) sample(pool[[as.character(k)]], 1), "")); dr <- learn_direction(rg, cc, tr); dr[is.na(dr)] <- 0
      auc_of(score_set(C$R, rg[dr > 0], rg[dr < 0]), C$y) })
    data.table(sig_id = pm, task = task, external = ext, n_present = length(pres), auc = a, null_median = median(nul, na.rm = TRUE), null_q95 = quantile(nul, .95, na.rm = TRUE),
               p_emp = (1 + sum(nul >= a, na.rm = TRUE)) / (sum(!is.na(nul)) + 1), exceed = a > quantile(nul, .95, na.rm = TRUE)) })) }
sg <- rbindlist(mclapply(names(sigs), run, mc.cores = as.integer(Sys.getenv("NCORES", "1")), mc.preschedule = FALSE))
sg[, q_bh := p.adjust(p_emp, "BH"), by = .(task, external)]
rep17 <- fread(file.path(D, "processed/audit/replicating_signatures.csv"))$pmid
sg[, in_17 := as.integer(sig_id) %in% rep17]
fwrite(sg, file.path(OUT, "analysis06_signatures_aaa_vs_aod.csv"))
su <- sg[external == TRUE, .(n = .N, median_auc = median(auc), auc_q25 = quantile(auc, .25), auc_q75 = quantile(auc, .75), median_null_median = median(null_median),
                             median_null_q95 = median(null_q95), n_exceed_q95 = sum(exceed), expected_exceed = round(.N * 0.05, 1), n_q_lt_0.10 = sum(q_bh < .10),
                             n_auc_lt_0.5 = sum(auc < .5), in17_n = sum(in_17), in17_exceed = sum(exceed & in_17), in17_median_auc = median(auc[in_17])), by = task]
print(su[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]); fwrite(su, file.path(OUT, "analysis06_signatures_aaa_vs_aod_summary.csv"))
w <- dcast(sg[external == TRUE], sig_id ~ task, value.var = "auc"); cat("paired: AUC(AAA vs AOD) - AUC(AAA vs donor) median", round(median(w$AAA_vs_AOD - w$AAA_vs_donor, na.rm = TRUE), 3),
  "; Spearman", round(cor(w$AAA_vs_AOD, w$AAA_vs_donor, method = "spearman", use = "complete"), 3), "; n", sum(complete.cases(w)), "\n")
## LRT summary (existing in-sample composition-plus-signature models)
ci <- fread(file.path(D, "processed/audit/audit_composition_incremental.csv")); ci[, in_17 := sig_id %in% rep17]
ls <- ci[, .(n = .N, median_auc_sig = median(auc_sig), median_auc_comp = median(auc_comp), median_auc_comp_plus_sig = median(auc_comp_plus_sig),
             median_delta_auc = median(auc_comp_plus_sig - auc_comp), n_lrt_p05 = sum(lrt_p < .05), n_fdr10 = sum(fdr < .1), expected_p05 = round(.N * .05, 1),
             in17_n = sum(in_17), in17_lrt_p05 = sum(in_17 & lrt_p < .05), in17_fdr10 = sum(in_17 & fdr < .1)), by = heldout]
print(ls[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)]); fwrite(ls, file.path(OUT, "analysis04_composition_incremental_lrt_summary.csv"))
cat("signatures with FDR<0.1 in LRT:\n"); print(ci[fdr < .1, .(sig_id, heldout, auc_sig = round(auc_sig, 3), auc_comp = round(auc_comp, 3), auc_comp_plus_sig = round(auc_comp_plus_sig, 3), lrt_p = signif(lrt_p, 3), fdr = signif(fdr, 3), in_17)])
