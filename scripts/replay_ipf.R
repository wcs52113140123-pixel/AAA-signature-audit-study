# Independent reproduction of the IPF analysis using full-precision thresholds.
# Usage: Rscript --vanilla scripts/replay_ipf.R ipf/matrices derived/replay
args=commandArgs(TRUE)
mdir=args[1];out=args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
library(parallel)
src=Sys.getenv("SIGCALIB_R", "vendor/sigcalib/R")
source(file.path(src,"core.R"))
source(file.path(src,"calibration.R"))
source("scripts/joint_null.R")
RNGkind("Mersenne-Twister","Inversion","Rejection")
a=read.csv("ipf/audit_per_cohort.csv")
S=read.csv("ipf/signatures.csv",colClasses="character")
G=strsplit(setNames(S$genes_hgnc,S$sig)," ")
REP=unique(a$heldout)
stopifnot(length(REP)==12,length(G)==90,nrow(a)==1080)
readco=function(n){
 X=as.matrix(read.csv(gzfile(file.path(mdir,paste0(n,".csv.gz"))),row.names=1,check.names=FALSE))
 l=read.csv(file.path(mdir,paste0(n,".labels.csv")),colClasses="character")
 stopifnot(identical(colnames(X),l$sample))
 cat(n,nrow(X),sum(l$y==1),sum(l$y==0),"\n");flush.console()
 prepare_cohort(X,as.integer(l$y))
}
co=lapply(setNames(REP,REP),readco)
a$recalc=mapply(function(k,h).score_heldout(G[[k]],co,h),a$sig,a$heldout)
write.csv(a,file.path(out,"rebuilt_auc.csv"),row.names=FALSE)
print(table(a$heldout,abs(a$auc-a$recalc)>1e-10))
# Cache integer gene indices in each cohort. Preserve gene order, seed and double-precision arithmetic.
U=unique(unlist(lapply(co,function(c)rownames(c$R))))
ii=lapply(co,function(c)match(U,rownames(c$R)))
sm=sapply(co,function(c)c$smd[U])
dr=lapply(REP,function(h){d=sign(rowMeans(sm[,REP!=h],na.rm=TRUE)); d[!is.finite(d)]=0;d});names(dr)=REP
lookup=setNames(seq_along(U),U)
score_fast=function(g,h){
 i=ii[[h]][g]; g=g[!is.na(i)];i=i[!is.na(i)]
 z=co[[h]];d=dr[[h]][g];u=i[d>0];v=i[d<0]
 if(!length(u)&&!length(v))return(NA_real_)
 x=if(length(u))colMeans(z$R[u,,drop=FALSE])else 0
 y=if(length(v))colMeans(z$R[v,,drop=FALSE])else 0
 auc_mw(x-y,z$y)
}
stopifnot(all(abs(a$recalc-mapply(function(k,h)score_fast(match(G[[k]],U),h),a$sig,a$heldout))<1e-12))
X=readRDS(file.path(out,"precision.rds"))
a$null_q95=mapply(function(s,h)unname(quantile(X[[h]][[s]]$nul,.95,na.rm=TRUE)),a$sig,a$heldout)
a$auc=a$recalc
aud=lapply(setNames(S$sig,S$sig),function(k)a[a$sig==k,])
# Replace the expensive repeated string lookup only. Check the same scores with the package above.
mr=lapply(co,function(z)rowMeans(z$R))
one=function(s){
 x=aud[[s]];x=x[x$external & x$informative,];hs=x$heldout
 common=Reduce(intersect,lapply(hs,function(h)rownames(co[[h]]$R)))
 M=rowMeans(sapply(hs,function(h)mr[[h]][common]))
 dec=cut(rank(M),10,labels=FALSE); pool=split(match(common,U),dec); br=quantile(M,seq(0,1,.1))
 g=G[[s]];mg=rowMeans(sapply(hs,function(h)mr[[h]][g]),na.rm=TRUE)
 d=pmin(pmax(findInterval(mg,br,rightmost.closed=TRUE),1),10);d=d[is.finite(mg)]
 set.seed(100000+match(s,S$sig))
 N=t(replicate(1000,{rg=unique(vapply(d,function(k)sample(pool[[k]],1),integer(1))); vapply(hs,function(h)score_fast(rg,h),0)}))
 colnames(N)=hs
 list(null=N,q=setNames(x$null_q95,hs),auc=setNames(x$auc,hs))
}
J=lapply(S$sig,one);names(J)=S$sig
getrow=function(s,h,Z){z=Z[[h]][[s]];c(auc=z$auc,q=unname(quantile(z$nul,.95,na.rm=TRUE)),md=median(z$nul,na.rm=TRUE),p=empirical_p(z$auc,z$nul))}
mm=t(mapply(getrow,a$sig,a$heldout,MoreArgs=list(Z=X)))
print(colSums(abs(mm-as.matrix(a[c("auc","null_q95","null_median","p_emp")]))>1e-10))
stopifnot(max(abs(mm-as.matrix(a[c("auc","null_q95","null_median","p_emp")])))<1e-10)
for(k in names(J)){
 j=J[[k]]
 for(h in names(j$q)){
  u=X[[h]][[k]];j$q[h]=quantile(u$nul,.95,na.rm=T);j$auc[h]=u$auc
 }
 J[[k]]=j
}
r=joint_summary(J);print(r$tab)
ref=as.matrix(read.csv("ipf/joint_counts.csv"));print(sum(ref!=r$counts))
print(max(abs(r$p_sig-read.csv("ipf/joint_calls.csv")$p_joint)))
stopifnot(all(ref==r$counts))
saveRDS(J,file.path(out,"joint_null.rds"))
write.csv(r$counts,file.path(out,"joint_counts.csv"),row.names=FALSE)
write.csv(r$tab,file.path(out,"joint_summary.csv"))
write.csv(data.frame(signature=names(J),p_joint=r$p_sig,q_joint=p.adjust(r$p_sig,"BH")),file.path(out,"joint_calls.csv"),row.names=FALSE)

K=read.csv("ipf/composition_baseline.csv")
retain=function(keep)lapply(J,function(j){k=intersect(names(j$q),keep);list(null=j$null[,k,drop=FALSE],q=j$q[k],auc=j$auc[k])})
cat("Historical ten-cohort filter for comparison only\n")
old=joint_summary(retain(setdiff(K$cohort,c("GSE24206","GSE21369"))));print(old$tab)
keep=K$cohort[K$n_ipf>=8 & K$n_other>=8 & K$cohort %in% a$heldout];stopifnot(length(keep)==8)
r8=joint_summary(retain(keep));print(r8$tab)
write.csv(data.frame(rule=rownames(r8$tab),r8$tab),file.path(out,"exact_min8.csv"),row.names=FALSE)
write.csv(r8$counts,file.path(out,"exact_min8_counts.csv"),row.names=FALSE)
for(q in c(.8,.9,.95,.99)){
 jp=J
 for(k in names(J))for(h in names(J[[k]]$q))jp[[k]]$q[h]=quantile(X[[h]][[k]]$nul,q,na.rm=T)
 print(joint_summary(jp)$tab)
}
print(joint_summary(J[S$sig[S$source=="full text"]])$tab)
print(joint_summary(J[S$sig[S$roles_known=="True"]])$tab)
print(c(r$rate,median(unlist(lapply(J,function(j){d=cor(j$null,method="spearman");d[upper.tri(d)]})))))
if(file.exists(file.path(out,"other_diseases.rds"))){
 Y=readRDS(file.path(out,"other_diseases.rds"));b=read.csv("ipf/diseased_control.csv")
 m=t(mapply(getrow,b$sig,b$cohort,MoreArgs=list(Z=Y)))
 stopifnot(max(abs(m-as.matrix(b[c("auc","null_q95","null_median","p")])))<1e-10)
}

