# coloc.abf of AAAgen (cc) vs QTL (quant) on harmonised per-test input files.
# Input: a TSV with columns test_id, gene_id, snp, beta1, se1, maf1, beta2, se2, maf2, n2 [, sdY (if given: QTL trait SD, e.g. 1 for standardised protein; GWAS MAF used)]
# Usage: Rscript 21_coloc_abf.R input.tsv output.tsv
suppressPackageStartupMessages({library(coloc); library(data.table)})
a <- commandArgs(TRUE); d <- fread(a[1])
N1 <- 1125328; s1 <- 39221/1125328
res <- rbindlist(lapply(split(d, d$test_id), function(x){
  usesd <- "sdY" %in% names(x) && is.finite(x$sdY[1])
  if(usesd) x[, maf2 := maf1]
  x <- x[is.finite(beta1)&is.finite(se1)&se1>0&is.finite(beta2)&is.finite(se2)&se2>0&is.finite(maf2)&maf2>0&maf2<1]
  x <- x[!duplicated(snp)]
  if(nrow(x) < 50) return(NULL)
  d1 <- list(beta=x$beta1, varbeta=x$se1^2, snp=x$snp, type="cc", N=N1, s=s1, MAF=pmin(pmax(x$maf1,1e-4),0.5))
  d2 <- list(beta=x$beta2, varbeta=x$se2^2, snp=x$snp, type="quant", N=x$n2[1], MAF=pmin(x$maf2,0.5))
  if(usesd) d2$sdY <- x$sdY[1]
  invisible(capture.output(r1 <- suppressMessages(suppressWarnings(coloc.abf(d1, d2, p1=1e-4, p2=1e-4, p12=1e-5)))))
  invisible(capture.output(r2 <- suppressMessages(suppressWarnings(coloc.abf(d1, d2, p1=1e-4, p2=1e-4, p12=5e-6)))))
  z1 <- x$beta1/x$se1; z2 <- x$beta2/x$se2
  top <- which.max(r1$results$SNP.PP.H4)
  i1 <- which.max(abs(z1)); i2 <- which.max(abs(z2))
  data.table(test_id=x$test_id[1], gene_id=x$gene_id[1], nsnps=nrow(x),
    PP.H0=r1$summary["PP.H0.abf"], PP.H1=r1$summary["PP.H1.abf"], PP.H2=r1$summary["PP.H2.abf"],
    PP.H3=r1$summary["PP.H3.abf"], PP.H4=r1$summary["PP.H4.abf"], PP.H4_p12_5e6=r2$summary["PP.H4.abf"],
    top_snp_H4=x$snp[top], top_snp_SNPPPH4=r1$results$SNP.PP.H4[top],
    gwas_min_p=2*pnorm(-max(abs(z1))), qtl_min_p=2*pnorm(-max(abs(z2))),
    # direction: sign of (GWAS z * QTL z) at the top H4 SNP -> + means higher expression/protein ~ higher AAA risk
    dir_at_topH4=sign(z1[top]*z2[top]), qtl_lead_snp=x$snp[i2])
}))
fwrite(res, a[2], sep="\t")
cat("tests:", length(unique(d$test_id)), " coloc rows:", nrow(res), "\n")
