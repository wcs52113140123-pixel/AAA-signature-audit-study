## Run from the extracted AAA-signature-audit root.
## Rscript --vanilla scripts/check_ipf.R
## Optional: supply the path to the saved joint_null.rds as argument 1.
## Read-only. This post hoc filter does not refit directions or re-draw null sets.
args <- commandArgs(trailingOnly=TRUE)
a <- read.csv("ipf/audit_per_cohort.csv")
s <- read.csv("ipf/signatures.csv",colClasses="character")
b <- read.csv("ipf/composition_baseline.csv")
b <- subset(b,cohort %in% unique(a$heldout))
stopifnot(nrow(a)==1080, length(unique(s$sig))==90, nrow(b)==12,
          !anyDuplicated(b$cohort), !anyDuplicated(a[c("sig","heldout")]),
          all(a$informative==(a$null_q95<.999)),all(a$exceeds_null==(a$auc>a$null_q95)))
sets <- list(main=b$cohort, script46=setdiff(b$cohort,c("GSE24206","GSE21369")),
             min8=b$cohort[b$n_ipf>=8 & b$n_other>=8])
obs <- function(keep){
 d <- subset(a, external & informative & heldout %in% keep)
 f <- tapply(d$exceeds_null,d$sig,mean)
 stopifnot(length(f)==90, !anyNA(f))
 c(evaluations=nrow(d),lenient=sum(f>=0.5),strict=sum(f==1))
}
print(sapply(sets, obs))
print(b[!b$cohort %in% sets$min8,c("cohort","n_ipf","n_other")])
if (!length(args)){
 message("Observed counts only. Joint null draws were not supplied. No new expectation or P value computed.")
} else {
 J <- readRDS(args[[1]])
 stopifnot(setequal(names(J),s$sig),length(J)==90)
 for (id in names(J)){
  j <- J[[id]]
  d <- subset(a, sig==id & external & informative)
  h <- names(j$q)
  stopifnot(nrow(j$null)==1000, setequal(h,d$heldout), identical(h,colnames(j$null)),identical(h,names(j$auc)),
            all(is.finite(j$null)),max(abs(d$null_q95-j$q[d$heldout]))<1e-10,max(abs(d$auc-j$auc[d$heldout]))<1e-10)
 }
 nullcounts <- function(keep){
  x <- vapply(J,function(j){
   k <- intersect(names(j$q),keep)
   stopifnot(length(k)>0)
   rowSums(sweep(j$null[,k,drop=FALSE],2,j$q[k],">"))
  },numeric(1000))
  n <- vapply(J,function(j)length(intersect(names(j$q),keep)),integer(1))
  cbind(L=rowSums(sweep(x,2,ceiling(n/2),">=")),S=rowSums(sweep(x,2,n,"==")))
 }
 ref <- read.csv("ipf/joint_counts.csv")
 stopifnot(all(nullcounts(sets$main)==as.matrix(ref[,c("L","S")])))
 for (lab in names(sets)){
  keep <- sets[[lab]]
  h <- obs(keep)[2:3]
  C <- nullcounts(keep)
  cat(lab,"\n")
  print(data.frame(observed=h,expected=colMeans(C),lo=apply(C,2,quantile,.025),hi=apply(C,2,quantile,.975),
      p=(1+colSums(sweep(C,2,h,">=")))/(nrow(C)+1)))
 }
}

if(length(args)){
 expected=read.csv("ipf/sensitivity_joint_null.csv")
 stopifnot(all(nullcounts(sets$min8)==as.matrix(read.csv("ipf/min8_counts.csv"))))
 for(i in c(1L,2L)){
  k=sets$min8
  b=nullcounts(k)[,i]
  v=c(obs(k)[1+i],mean(b),quantile(b,c(.025,.975)),(1+sum(b>=obs(k)[1+i]))/1001)
  stopifnot(all(abs(v-as.numeric(unlist(expected[14+i,3:7])))<1e-10))
 }
}
