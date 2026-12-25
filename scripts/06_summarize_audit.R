# 06_summarize_audit.R — derived audit summaries (run after 04_run_audit.R)
#   per-signature primary replication, within-AAA tasks, stated directions, paired wall-stress,
#   reported-vs-external AUC, NNLS deconvolution (sc reference publication), composition baselines.
# Consolidates analyses first run interactively. The publication analysis adds HGNC symbol harmonization throughout.
suppressPackageStartupMessages({ library(data.table); library(nnls) })
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
A <- file.path(D, "processed/audit"); sink(file.path(A, "summary_log.txt"), split = TRUE)
p  <- fread(file.path(A, "audit_primary_loco.csv")); tk <- fread(file.path(A, "audit_within_aaa_tasks.csv"))
sa <- fread(file.path(D, "meta/signature_atlas_full.csv"))[eligible == "yes"]
gl <- fread(file.path(D, "meta/signature_genes_long.csv"))[stage == "final" & hgnc_symbol != "" & hgnc_mapping != "ambiguous_alias"]
coh <- load_primary(); sec <- load_secondary()

## 1. cohort informativeness + primary outcome
inf <- p[, .(n_sigs = .N, null_median = round(median(null_median, na.rm = TRUE), 3), null_q95 = round(median(null_q95, na.rm = TRUE), 3),
             frac_q95_eq1 = round(mean(null_q95 >= 0.999, na.rm = TRUE), 3), obs_auc_median = round(median(auc, na.rm = TRUE), 3)), by = heldout]
print(inf); informative <- inf[null_q95 < 0.999, heldout]; cat("informative cohorts:", informative, "\n")
p[, exceed := auc > null_q95]
pe <- p[heldout %in% informative & external == TRUE & !is.na(auc)]
per_sig <- pe[, .(n_inf_ext = .N, n_exceed = sum(exceed), mean_pct = mean(pct_vs_null)), by = sig_id]
per_sig[, replicates := n_exceed >= ceiling(n_inf_ext / 2)]
bt <- binom.test(sum(per_sig$replicates), nrow(per_sig))
cat("\nPRIMARY: evaluable", nrow(per_sig), "; replicate", sum(per_sig$replicates), "=", round(mean(per_sig$replicates), 3),
    "95% CI", round(bt$conf.int, 3), "; mean null pct", round(mean(per_sig$mean_pct), 3),
    "; median obs AUC", round(median(pe$auc), 3), "null median", round(median(pe$null_median), 3), "\n")

## 2. within-AAA secondary tasks
tk[, p_emp := 1 - pct_vs_null]; tk[, fdr := p.adjust(p_emp, "BH"), by = task]
print(tk[, .(n = .N, auc_median = round(median(auc, na.rm = TRUE), 3), null_median = round(median(null_median, na.rm = TRUE), 3),
             exceed_q95 = sum(auc > null_q95, na.rm = TRUE), below_q05 = sum(pct_vs_null < 0.05, na.rm = TRUE), fdr_lt_0.1 = sum(fdr < 0.1, na.rm = TRUE)), by = task])

## 3. replication by validation practice
small <- c("GSE7084", "GSE183464", "GSE202267", "GSE269845")
val_g <- regmatches(sa$validation_datasets, gregexpr("GSE[0-9]+", sa$validation_datasets))
cat("papers validating on >=1 small uninformative cohort:", sum(sapply(val_g, function(v) any(v %in% small))), "/", nrow(sa), "\n")
only_small_ext <- sapply(seq_len(nrow(sa)), function(i) { v <- setdiff(val_g[[i]], regmatches(sa$training_datasets[i], gregexpr("GSE[0-9]+", sa$training_datasets[i]))[[1]]); length(v) > 0 && all(v %in% c(small, "GSE47472", "GSE57691")) })
cat("papers whose only external validation is small cohorts and/or GSE47472/GSE57691:", sum(only_small_ext), "\n")
per_sig[, pmid := as.integer(sig_id)]
m <- merge(per_sig, sa[, .(pmid, validation_class, wet_lab_validation_yn, uses_GSE47472, provisional_abstract_only, year)], by = "pmid")
print(m[, .(n = .N, replicate_rate = round(mean(replicates), 3), mean_pct = round(mean(mean_pct), 3)), by = validation_class])
print(m[, .(n = .N, replicate_rate = round(mean(replicates), 3)), by = wet_lab_validation_yn])
fwrite(m, file.path(A, "per_signature_primary_summary.csv"))

## 4. author-stated directions
sd <- p[!is.na(auc_stated_dir) & heldout %in% informative & external == TRUE]
sd[, exceed_sd := auc_stated_dir > null_q95]
ps <- sd[, .(n = .N, ex = sum(exceed_sd), ex_learned = sum(exceed)), by = sig_id][, .(rep_stated = ex >= ceiling(n / 2), rep_learned = ex_learned >= ceiling(n / 2))]
cat("stated directions: replicate", sum(ps$rep_stated), "/", nrow(ps), " (learned on same set:", sum(ps$rep_learned), "); stated AUC<0.5:", sum(sd$auc_stated_dir < 0.5), "/", nrow(sd), "\n")

## 5. paired wall-stress (GSE205071)
sigl <- lapply(split(gl, gl$pmid), function(d) unique(d$hgnc_symbol)); sigl <- sigl[names(sigl) %in% unique(as.character(p$sig_id))]
t3 <- sec$high_vs_low_stress_GSE205071; pr3 <- readRDS(file.path(P, "GSE205071.rds"))$pheno; pid3 <- pr3$patient[match(colnames(t3$R), pr3$sample)]
paired_stat <- function(up, dn) { s <- score_set(t3$R, up, dn); if (all(is.na(s))) return(NA)
  dd <- tapply(seq_along(s), pid3, function(ix) { h <- ix[t3$y[ix] == 1]; l <- ix[t3$y[ix] == 0]; if (length(h) && length(l)) mean(s[h]) - mean(s[l]) else NA }); mean(dd > 0, na.rm = TRUE) }
set.seed(7); pool3 <- split(names(t3$decile), t3$decile)
pp <- rbindlist(lapply(names(sigl), function(pm) { g <- intersect(sigl[[pm]], rownames(t3$R)); if (!length(g)) return(NULL)
  d <- learn_direction(g, coh, names(coh)); obs <- paired_stat(g[d > 0], g[d < 0])
  nul <- replicate(500, { rg <- unique(vapply(t3$decile[g], function(x) sample(pool3[[as.character(x)]], 1), "")); dr <- learn_direction(rg, coh, names(coh)); paired_stat(rg[dr > 0], rg[dr < 0]) })
  data.table(sig_id = pm, frac_pairs_higher = obs, null_q95 = quantile(nul, .95, na.rm = TRUE), pct = mean(nul < obs, na.rm = TRUE)) }))
cat("paired wall-stress: patients", length(unique(pid3)), "; exceed null q95:", sum(pp$frac_pairs_higher > pp$null_q95, na.rm = TRUE), "/", nrow(pp), "\n")
fwrite(pp, file.path(A, "audit_paired_wallstress.csv"))

## 6. reported vs external AUC
num <- lapply(sa$auc_reported, function(x) { v <- as.numeric(regmatches(x, gregexpr("0\\.[0-9]+|1\\.0+\\b", x))[[1]]); v[v >= 0.5 & v <= 1] })
sa[, rep_auc_med := sapply(num, function(v) if (length(v)) median(v) else NA_real_)][, rep_auc_max := sapply(num, function(v) if (length(v)) max(v) else NA_real_)]
ex <- p[heldout %in% informative & external == TRUE, .(obs_ext_auc = median(auc, na.rm = TRUE), null_med = median(null_median, na.rm = TRUE)), by = sig_id][, pmid := as.integer(sig_id)]
cmp <- merge(ex, sa[, .(pmid, rep_auc_med, rep_auc_max, validation_class)], by = "pmid")[!is.na(rep_auc_med)]
w <- wilcox.test(cmp$rep_auc_med, cmp$obs_ext_auc, paired = TRUE)
cat("reported vs external (n =", nrow(cmp), "): median", round(median(cmp$rep_auc_med), 3), "vs", round(median(cmp$obs_ext_auc), 3), "null", round(median(cmp$null_med), 3), "; paired Wilcoxon p =", signif(w$p.value, 3), "\n")
fwrite(cmp, file.path(A, "audit_reported_vs_external_auc.csv"))

## 7. NNLS deconvolution with sc reference publication (harmonized symbols, reference-absent genes removed)
ref <- as.matrix(fread(file.path(P, "scrna/celltype_reference.csv")), rownames = 1); lr <- log2(ref + 1)
mk <- unique(unlist(lapply(colnames(lr), function(ct) { others <- apply(lr[, setdiff(colnames(lr), ct), drop = FALSE], 1, max)
  fc <- lr[, ct] - others; g <- names(sort(fc[fc > 1 & ref[, ct] > 20], decreasing = TRUE)); head(g, 50) })))
cat("deconvolution marker genes:", length(mk), "\n")
deconv <- function(X, off = 0) { g <- intersect(mk, rownames(X)); B <- 2^X[g, , drop = FALSE] - off; B[B < 0] <- 0
  S <- ref[g, ]; S <- sweep(S, 2, colSums(S), "/") * 1e6; B <- sweep(B, 2, colSums(B), "/") * 1e6
  W <- t(apply(B, 2, function(b) { f <- nnls(S, b)$x; f / sum(f) })); colnames(W) <- colnames(S); attr(W, "n_markers") <- length(g); W }
ids <- sub("\\.rds$", "", list.files(P, pattern = "^GSE.*rds$")); offs <- c(GSE183464 = 1, GSE269845 = 1)
props <- rbindlist(lapply(ids, function(k) { s <- readRDS(file.path(P, paste0(k, ".rds"))); X <- harmonize_symbols(s$expr); X <- X[!is.na(rownames(X)), , drop = FALSE]
  W <- deconv(X, ifelse(k %in% names(offs), 1, 0))
  data.table(cohort = k, sample = rownames(W), group = s$pheno$group[match(rownames(W), s$pheno$sample)], n_markers = attr(W, "n_markers"), W) }))
props[, immune := Macrophage_Mono + T + B + Plasma + NK + DC + Neutrophil + Mast]
fwrite(props, file.path(P, "deconv_nnls_props.csv"))
print(props[, .(n = .N, SMC = round(mean(SMC), 3), Fibro = round(mean(Fibroblast), 3), Mac = round(mean(Macrophage_Mono), 3), immune = round(mean(immune), 3), markers = n_markers[1]), by = .(cohort, group)][order(cohort, group)])

## 8. composition baselines (informative cohorts)
pr <- props
s232 <- readRDS(file.path(P, "GSE232911.rds")); pid <- s232$pheno$patient[match(pr[cohort == "GSE232911"]$sample, s232$pheno$sample)]
c232 <- pr[cohort == "GSE232911"][, patient := pid][, .(SMC = mean(SMC), immune = mean(immune)), by = patient]
c576 <- pr[cohort == "GSE57691" & group %in% c("AAA", "Control"), .(sample, SMC, immune)]
compo <- list(GSE57691 = data.frame(SMC = c576$SMC, immune = c576$immune, row.names = c576$sample),
              GSE232911 = data.frame(SMC = c232$SMC, immune = c232$immune, row.names = c232$patient))
for (k in names(compo)) stopifnot(all(colnames(coh[[k]]$X) %in% rownames(compo[[k]])))
comp_auc <- rbindlist(lapply(names(compo), function(k) { cm <- compo[[k]][colnames(coh[[k]]$X), ]; y <- coh[[k]]$y
  data.table(cohort = k, n = length(y), auc_lowSMC = auc_of(-cm$SMC, y), auc_highImmune = auc_of(cm$immune, y), auc_immune_minus_SMC = auc_of(cm$immune - cm$SMC, y),
             sig_median_auc = median(p[heldout == k & external == TRUE]$auc, na.rm = TRUE), sig_median_auc_all = median(p[heldout == k]$auc, na.rm = TRUE),
             null_median = median(p[heldout == k]$null_median, na.rm = TRUE)) }))
print(comp_auc[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)])
fwrite(comp_auc, file.path(A, "composition_unfitted_auc.csv"))
incr <- function(genes, h) { train <- setdiff(names(coh), h); present <- intersect(genes, rownames(coh[[h]]$R)); if (length(present) < ceiling(length(genes) / 2)) return(NULL)
  dir <- learn_direction(present, coh, train); sc <- score_set(coh[[h]]$R, present[dir > 0], present[dir < 0]); if (all(is.na(sc))) return(NULL)
  d <- data.frame(y = coh[[h]]$y, s = as.numeric(scale(sc)), compo[[h]][colnames(coh[[h]]$X), ])
  m0 <- suppressWarnings(glm(y ~ SMC + immune, binomial, d)); m1 <- suppressWarnings(glm(y ~ SMC + immune + s, binomial, d))
  data.frame(heldout = h, auc_sig = auc_of(d$s, d$y), auc_comp = auc_of(fitted(m0), d$y), auc_comp_plus_sig = auc_of(fitted(m1), d$y), lrt_p = anova(m0, m1, test = "LRT")$`Pr(>Chi)`[2]) }
ext <- unique(p[heldout %in% names(compo) & external == TRUE, .(sig_id, heldout)])
ci <- rbindlist(lapply(seq_len(nrow(ext)), function(i) { r <- incr(sigl[[as.character(ext$sig_id[i])]], ext$heldout[i]); if (is.null(r)) NULL else cbind(sig_id = ext$sig_id[i], r) }))
ci[, fdr := p.adjust(lrt_p, "BH"), by = heldout]
print(ci[, .(n = .N, auc_sig_med = round(median(auc_sig), 3), auc_comp_med = round(median(auc_comp), 3), auc_comp_plus_sig_med = round(median(auc_comp_plus_sig), 3), n_fdr10 = sum(fdr < 0.1)), by = heldout])
fwrite(ci, file.path(A, "audit_composition_incremental.csv"))
sink()
