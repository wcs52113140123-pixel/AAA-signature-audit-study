# 32b_analysis01_replication_null_B20000.R — identical to 32_analysis01_replication_null.R but on B = 20000 informative-cohort nulls (30b).
# (1) per-signature, per-cohort empirical one-sided p = (1 + #null >= obs) / (B + 1) in informative external cohorts;
#     combined by Fisher and Stouffer; BH over evaluable signatures.
# (2) replicate corpora: the identical criteria applied to matched random pseudo-signatures (one null draw per
#     signature x cohort, evaluated against the leave-that-draw-out null) -> expected count, P(>= obs), excess.
#     Variant A: independent draws per cohort (as the engine's null). Variant B: one shared random gene set per
#     signature across both cohorts (preserves cross-cohort dependence; decile match taken in GSE57691).
# (3) strata single- vs dual-cohort; sensitivity excluding abstract-only papers.
suppressPackageStartupMessages({ library(data.table); library(parallel) })
source(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),"/scripts/03_audit_engine.R"))
OUT <- file.path(D, "processed/audit/phase2"); RNGkind("L'Ecuyer-CMRG"); set.seed(20261207)
res <- readRDS(file.path(OUT, "null_matrices_B20000_informative.rds")); coh <- readRDS(file.path(OUT, "cohorts_primary_publication.rds"))
sa <- fread(file.path(D, "meta/signature_atlas_full.csv"))[eligible == "yes"]
disc_of <- function(pm) { r <- sa[pmid == as.integer(pm)]; unique(regmatches(r$training_datasets, gregexpr("GSE[0-9]+", r$training_datasets))[[1]]) }
INF <- c("GSE57691", "GSE232911")
emp_p <- function(x, nul) { nul <- nul[!is.na(nul)]; (1 + sum(nul >= x)) / (length(nul) + 1) }
fisher <- function(p) pchisq(-2 * sum(log(p)), 2 * length(p), lower.tail = FALSE)
stouffer <- function(p) pnorm(sum(qnorm(1 - p)) / sqrt(length(p)), lower.tail = FALSE)
## ---- observed ----
ev <- rbindlist(lapply(res, function(r) { o <- as.data.table(r$obs); o[, sig_id := r$pm]; o[, external := !(heldout %in% disc_of(r$pm))]
  o <- o[heldout %in% INF & external & !is.na(auc)]; if (!nrow(o)) return(NULL)
  o[, `:=`(null_q95 = sapply(heldout, function(h) quantile(r$nul[, h], .95, na.rm = TRUE)), null_q99 = sapply(heldout, function(h) quantile(r$nul[, h], .99, na.rm = TRUE)),
           p_emp = mapply(function(a, h) emp_p(a, r$nul[, h]), auc, heldout))]; o }))
ps <- ev[, .(n_inf_ext = .N, cohorts = paste(heldout, collapse = ";"), aucs = paste(round(auc, 3), collapse = ";"), p_emp = paste(signif(p_emp, 3), collapse = ";"),
             n_exceed95 = sum(auc > null_q95), n_exceed99 = sum(auc > null_q99), p_fisher = fisher(p_emp), p_stouffer = stouffer(p_emp)), by = sig_id]
ps[, `:=`(rep_lenient = n_exceed95 >= ceiling(n_inf_ext / 2), rep_strict = n_exceed95 == n_inf_ext, rep_q99 = n_exceed99 >= ceiling(n_inf_ext / 2),
          q_fisher = p.adjust(p_fisher, "BH"), q_stouffer = p.adjust(p_stouffer, "BH"))]
ab <- sa[, .(sig_id = as.character(pmid), abstract_only = provisional_abstract_only == TRUE | provisional_abstract_only == "True")]
ps <- merge(ps, ab, by = "sig_id", all.x = TRUE)
ps[, `:=`(q_fisher_excl_abs = NA_real_, q_stouffer_excl_abs = NA_real_)]
ps[abstract_only == FALSE, `:=`(q_fisher_excl_abs = p.adjust(p_fisher, "BH"), q_stouffer_excl_abs = p.adjust(p_stouffer, "BH"))]
fwrite(ps[order(p_fisher)], file.path(OUT, "analysis01_per_signature_combined_p_B20000.csv"))
## ---- counting function (same criteria for observed and null corpora) ----
count_all <- function(d) {   # d: sig_id, n_inf_ext, n_exceed95, n_exceed99, p_fisher, p_stouffer, abstract_only
  d[, `:=`(rl = n_exceed95 >= ceiling(n_inf_ext / 2), rs = n_exceed95 == n_inf_ext, r99 = n_exceed99 >= ceiling(n_inf_ext / 2))]
  qf <- p.adjust(d$p_fisher, "BH"); qs <- p.adjust(d$p_stouffer, "BH"); na <- d$abstract_only == FALSE
  qfa <- p.adjust(d$p_fisher[na], "BH")
  c(lenient = sum(d$rl), strict = sum(d$rs), q99 = sum(d$r99), fisher_q05 = sum(qf < .05), fisher_q10 = sum(qf < .10), stouffer_q05 = sum(qs < .05), stouffer_q10 = sum(qs < .10),
    fisher_p05 = sum(d$p_fisher < .05),
    lenient_single = sum(d$rl[d$n_inf_ext == 1]), lenient_dual = sum(d$rl[d$n_inf_ext == 2]), strict_dual = sum(d$rs[d$n_inf_ext == 2]),
    q99_single = sum(d$r99[d$n_inf_ext == 1]), q99_dual = sum(d$r99[d$n_inf_ext == 2]),
    lenient_excl_abstract = sum(d$rl[na]), strict_excl_abstract = sum(d$rs[na]), fisher_q10_excl_abstract = sum(qfa < .10))
}
obs_counts <- count_all(copy(ps))
## ---- null corpora, variant A (independent per-cohort pseudo-signatures, leave-draw-out null) ----
NL <- lapply(split(ev, by = "sig_id"), function(e) { r <- res[[e$sig_id[1]]]; lapply(setNames(e$heldout, e$heldout), function(h) { v <- r$nul[, h]; v[!is.na(v)] }) })
R <- 1000
one_corpus_A <- function(i) {
  d <- rbindlist(lapply(names(NL), function(s) { L <- NL[[s]]
    z <- t(vapply(L, function(v) { b <- sample.int(length(v), 1); x <- v[b]; w <- v[-b]
      c(x > quantile(w, .95), x > quantile(w, .99), (1 + sum(w >= x)) / (length(w) + 1)) }, numeric(3)))
    data.table(sig_id = s, n_inf_ext = nrow(z), n_exceed95 = sum(z[, 1]), n_exceed99 = sum(z[, 2]), p_fisher = fisher(z[, 3]), p_stouffer = stouffer(z[, 3])) }))
  d <- merge(d, ab, by = "sig_id", all.x = TRUE); count_all(d) }
t0 <- Sys.time(); nullA <- do.call(rbind, mclapply(seq_len(R), one_corpus_A, mc.cores = as.integer(Sys.getenv("NCORES", "1")), mc.set.seed = TRUE)); cat("variant A", format(Sys.time() - t0), "\n")
## ---- variant B: shared random gene set across the two cohorts for dual-evaluable signatures ----
gl <- fread(file.path(D, "meta/signature_genes_long.csv"))[stage == "final" & hgnc_symbol != "" & hgnc_mapping != "ambiguous_alias"]
sigs <- lapply(split(gl, gl$pmid), function(d) unique(d$hgnc_symbol))
both <- intersect(rownames(coh$GSE57691$R), rownames(coh$GSE232911$R)); dec <- coh$GSE57691$decile[both]; poolB <- split(names(dec), dec)
dual <- ps[n_inf_ext == 2, sig_id]
pseudo_dual <- function(s) {  # one shared random set: returns p and exceedances in both cohorts
  g <- intersect(sigs[[s]], both); rg <- unique(vapply(dec[g], function(k) sample(poolB[[as.character(k)]], 1), ""))
  z <- t(sapply(INF, function(h) { tr <- setdiff(names(coh), h); dd <- learn_direction(rg, coh, tr); dd[is.na(dd)] <- 0
    x <- auc_of(score_set(coh[[h]]$R, rg[dd > 0], rg[dd < 0]), coh[[h]]$y); v <- NL[[s]][[h]]
    c(x > quantile(v, .95), x > quantile(v, .99), emp_p(x, v)) }))
  data.table(sig_id = s, n_inf_ext = 2L, n_exceed95 = sum(z[, 1]), n_exceed99 = sum(z[, 2]), p_fisher = fisher(z[, 3]), p_stouffer = stouffer(z[, 3]), rho_dummy = 0) }
one_corpus_B <- function(i) {
  dB <- rbindlist(lapply(dual, pseudo_dual))[, rho_dummy := NULL]
  sing <- setdiff(names(NL), dual)
  dA <- rbindlist(lapply(sing, function(s) { v <- NL[[s]][[1]]; b <- sample.int(length(v), 1); x <- v[b]; w <- v[-b]
    data.table(sig_id = s, n_inf_ext = 1L, n_exceed95 = as.integer(x > quantile(w, .95)), n_exceed99 = as.integer(x > quantile(w, .99)),
               p_fisher = (1 + sum(w >= x)) / (length(w) + 1), p_stouffer = (1 + sum(w >= x)) / (length(w) + 1)) }))
  d <- merge(rbind(dA, dB), ab, by = "sig_id", all.x = TRUE); count_all(d) }
t0 <- Sys.time(); nullB <- do.call(rbind, mclapply(seq_len(R), one_corpus_B, mc.cores = as.integer(Sys.getenv("NCORES", "1")), mc.set.seed = TRUE)); cat("variant B", format(Sys.time() - t0), "\n")
saveRDS(list(A = nullA, B = nullB, obs = obs_counts), file.path(OUT, "analysis01_null_corpora_counts_B20000.rds"))
summ <- rbindlist(lapply(c("A", "B"), function(v) { N <- if (v == "A") nullA else nullB
  rbindlist(lapply(names(obs_counts), function(k) { x <- N[, k]; o <- obs_counts[[k]]
    data.table(null_variant = v, criterion = k, observed = o, null_mean = mean(x), null_median = median(x), null_q025 = quantile(x, .025), null_q975 = quantile(x, .975),
               p_ge_obs = (1 + sum(x >= o)) / (length(x) + 1), excess = o - mean(x), excess_lo = o - quantile(x, .975), excess_hi = o - quantile(x, .025),
               fdr_of_set = ifelse(o > 0, min(1, mean(x) / o), NA_real_)) })) }))
summ[, denominator := fifelse(grepl("single", criterion), sum(ps$n_inf_ext == 1), fifelse(grepl("dual", criterion), sum(ps$n_inf_ext == 2),
                       fifelse(grepl("excl_abstract", criterion), sum(ps$abstract_only == FALSE), nrow(ps))))]
fwrite(summ, file.path(OUT, "analysis01_replication_vs_null_corpora_B20000.csv"))
print(summ[null_variant == "A", .(criterion, denominator, observed, null_mean = round(null_mean, 2), q025 = null_q025, q975 = null_q975, p_ge_obs = signif(p_ge_obs, 3), excess = round(excess, 2), excess_lo, excess_hi, fdr_of_set = round(fdr_of_set, 2))])
print(summ[null_variant == "B", .(criterion, observed, null_mean = round(null_mean, 2), p_ge_obs = signif(p_ge_obs, 3), excess = round(excess, 2), excess_lo, excess_hi)])
cat("\nFDR list (Fisher q < 0.10):\n"); print(ps[q_fisher < 0.10, .(sig_id, n_inf_ext, aucs, p_emp, p_fisher = signif(p_fisher, 3), q_fisher = signif(q_fisher, 3), q_stouffer = signif(q_stouffer, 3), rep_lenient, abstract_only)])
cat("min achievable Fisher p (1 cohort):", 1 / 20001, " (2 cohorts):", fisher(c(1 / 20001, 1 / 20001)), "\n")
cat("of the 17 lenient replicators, q_fisher<0.05:", ps[rep_lenient == TRUE, sum(q_fisher < .05)], " q<0.10:", ps[rep_lenient == TRUE, sum(q_fisher < .10)], "\n")
