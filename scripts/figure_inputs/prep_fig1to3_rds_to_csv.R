# Export RDS-only inputs used by Fig 1-3 publication scripts to plain CSV (no computation beyond reshaping).
setwd(paste0(Sys.getenv("AAA_AUDIT_ROOT","."),""))
od <- "processed/figure_inputs/source_data/prep"; dir.create(od, showWarnings=FALSE, recursive=TRUE)
for (tag in c("B1000","B20000")) {
  f <- if (tag=="B1000") "processed/audit/phase2/analysis01_null_corpora_counts.rds" else "processed/audit/phase2/analysis01_null_corpora_counts_B20000.rds"
  a <- readRDS(f)
  for (v in c("A","B")) { m <- as.data.frame(a[[v]]); m$draw <- seq_len(nrow(m)); m$null_variant <- v; m$B <- tag
    write.csv(m, file.path(od, sprintf("analysis01_null_corpora_counts_%s_%s.csv", tag, v)), row.names=FALSE) }
  write.csv(data.frame(criterion=names(a$obs), observed=as.integer(a$obs), B=tag), file.path(od, sprintf("analysis01_observed_%s.csv", tag)), row.names=FALSE)
}
x <- readRDS("processed/audit/phase2/cohorts_primary_publication.rds")
n <- do.call(rbind, lapply(names(x), function(k) data.frame(cohort=k, n_case=sum(x[[k]]$y==1), n_ctrl=sum(x[[k]]$y==0), n_genes=nrow(x[[k]]$X))))
write.csv(n, file.path(od, "loco_cohort_group_sizes.csv"), row.names=FALSE)
print(n)
