
# 46_ipf_secondary.R  secondary analyses of the IPF audit
suppressPackageStartupMessages(library(parallel)); d <- Sys.getenv("SIGCALIB_R","vendor/sigcalib/R"); for (f in c("core.R","calibration.R","qc.R")) source(file.path(d, f)); source("scripts/joint_null.R"); NC <- as.integer(Sys.getenv("NCORES", "1"))
rd <- function(n) { X <- as.matrix(read.csv(gzfile(paste0("ipf/matrices/", n, ".csv.gz")), row.names = 1, check.names = FALSE)); L <- read.csv(paste0("ipf/matrices/", n, ".labels.csv"), colClasses = "character"); list(X = X, y = as.integer(L$y), sex = L$sex) }
S <- read.csv("ipf/signatures.csv", colClasses = "character"); G <- strsplit(setNames(S$genes_hgnc, S$sig), " "); aud <- readRDS("ipf/audit_b1000.rds"); J <- readRDS("ipf/joint_null.rds")
rowt <- function(lab, r) data.frame(analysis = lab, rule = rownames(r$tab), r$tab, row.names = NULL); out <- list(rowt("primary (12 families)", joint_summary(J)))
# thresholds, using quantiles of the per-cohort matched null
for (p in c(.80, .90, .95, .99)) { Jp <- lapply(names(J), function(s) { j <- J[[s]]; nl <- attr(aud[[s]], "null"); j$q <- vapply(names(j$q), function(h) unname(quantile(nl[[h]], p, na.rm = TRUE)), 0); j }); names(Jp) <- names(J); out[[length(out) + 1]] <- rowt(paste0("null percentile ", 100 * p), joint_summary(Jp)) }
ft <- S$sig[S$source == "full text"]; out[[length(out) + 1]] <- rowt(paste0("full-text extractions only (n=", length(ft), ")"), joint_summary(J[names(J) %in% ft]))
kn <- S$sig[S$roles_known == "True"]; out[[length(out) + 1]] <- rowt(paste0("discovery cohorts named (n=", length(kn), ")"), joint_summary(J[names(J) %in% kn]))
sizes <- subset(read.csv("ipf/cohorts.csv"),held_out=="yes" & n_ipf>=8 & n_control>=8)
stopifnot(nrow(sizes)==8)
big <- lapply(J, function(j) { k <- intersect(names(j$q), sizes$series); if (!length(k)) return(NULL); list(null = j$null[, k, drop = FALSE], q = j$q[k], auc = j$auc[k]) }); out[[length(out) + 1]] <- rowt("cohorts with >=8 donors per group" , joint_summary(big[!vapply(big, is.null, TRUE)]))
# gene-disjoint subsets
gs <- G[names(J)]; ov <- sapply(gs, function(a) sapply(gs, function(b) length(intersect(a, b)))); diag(ov) <- 0; cat("signature pairs sharing a gene:", sum(ov[upper.tri(ov)] > 0), "of", choose(length(gs), 2), "\n")
set.seed(1); ds <- t(replicate(2000, { o <- sample(length(gs)); keep <- integer(0); for (i in o) if (!any(ov[i, keep] > 0)) keep <- c(keep, i); r <- joint_summary(J[keep])$tab["lenient", ]; c(n = length(keep), r) }))
cat("gene-disjoint subsets\n"); print(apply(ds, 2, quantile, c(0, .025, .5, .975, 1))); write.csv(ds, "ipf/gene_disjoint_subsets.csv", row.names = FALSE)
res <- do.call(rbind, out); print(res, digits = 3); write.csv(res, "ipf/sensitivity_joint_null.csv", row.names = FALSE)
# diseased controls: IPF against other fibrotic lung disease; directions learned from IPF-versus-control cohorts of other families
REP <- c("GSE150910","GSE184316","GSE10667","GSE110147","GSE24206","GSE21369","GSE48149","GSE213001","GSE134692","GSE52463","GSE199949","GSE231693"); raw <- lapply(setNames(REP, REP), rd); co <- lapply(raw, function(z) prepare_cohort(z$X, z$y))
DI <- strsplit(setNames(S$nonexternal, S$sig), " ")
dz <- do.call(rbind, lapply(c("GSE150910","GSE231693","GSE110147","GSE48149"), function(h) { z <- rd(paste0("dz_", h)); C2 <- co; C2[[h]] <- prepare_cohort(z$X, z$y)
  do.call(rbind, mclapply(S$sig, function(s) { if (length(intersect(G[[s]], rownames(C2[[h]]$R))) < ceiling(.5 * length(G[[s]]))) return(NULL); a <- .score_heldout(G[[s]], C2, h); n <- matched_null(G[[s]], C2, h, 1000, 1)
    data.frame(sig = s, cohort = h, n_ipf = sum(z$y == 1), n_other = sum(z$y == 0), auc = a, null_median = median(n, na.rm = TRUE), null_q95 = unname(quantile(n, .95, na.rm = TRUE)), p = empirical_p(a, n), external = !(h %in% DI[[s]])) }, mc.cores = NC, mc.preschedule = FALSE)) })); stopifnot(is.numeric(dz$auc))
dz$exceeds <- dz$auc > dz$null_q95; write.csv(dz, "ipf/diseased_control.csv", row.names = FALSE); e <- dz[dz$external, ]
print(do.call(rbind, lapply(split(e, e$cohort), function(x) data.frame(cohort = x$cohort[1], n = nrow(x), med_auc = median(x$auc), null_med = median(x$null_median), exceed = sum(x$exceeds), expected = .05 * nrow(x), bh10 = sum(p.adjust(x$p, "BH") < .1)))))
# sex labels
nm <- c(REP, "GSE32537", "GSE47460"); for (n in nm) { z <- if (n %in% REP) raw[[n]] else rd(n); s <- sub("^[0-9]-", "", tolower(z$sex)); s <- c(m = "male", f = "female", male = "male", female = "female")[s]; if (all(is.na(s))) next
  q <- qc_sex_concordance(z$X, s); cat(n, "sex known", sum(!is.na(s)), "discordant", sum(q$concordant == FALSE, na.rm = TRUE), "XIST-chrY r", round(attr(q, "xist_chrY_cor"), 2), "\n"); write.csv(q, paste0("ipf/sexqc_", n, ".csv"), row.names = FALSE) }
# design that ignores families: every series is a cohort, only the named discovery series are non-external
ALL <- c(REP, "GSE47460", "GSE32537", "GSE92592", "GSE173355", "GSE15197", "GSE124685"); ca <- lapply(setNames(ALL, ALL), function(n) { z <- if (n %in% REP) raw[[n]] else rd(n); prepare_cohort(z$X, z$y) }); D2 <- strsplit(setNames(S$discovery, S$sig), " ")
a2 <- mclapply(S$sig, function(s) loco_audit(G[[s]], ca, discovery = D2[[s]], B = 1000, seed = 1, return_null = TRUE), mc.cores = NC, mc.preschedule = FALSE); names(a2) <- S$sig; saveRDS(a2, "ipf/audit_ignore_families.rds")
A2 <- do.call(rbind, lapply(S$sig, function(s) cbind(sig = s, a2[[s]]))); write.csv(A2, "ipf/audit_ignore_families.csv", row.names = FALSE); rc <- replication_calls(a2); cat("ignoring families: replicate", sum(rc$rule_lenient), "of", nrow(rc), "\n")
r1 <- read.csv("ipf/replication_calls.csv"); print(table(family = r1$rule_lenient[match(rc$signature, r1$signature)], ignoring = rc$rule_lenient))

