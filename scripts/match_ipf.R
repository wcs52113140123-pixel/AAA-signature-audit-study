library(parallel)
args=commandArgs(TRUE);mdir=args[1];out=args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
src=Sys.getenv("SIGCALIB_R","vendor/sigcalib/R")
source(file.path(src,"core.R")); source(file.path(src,"calibration.R"));source("scripts/joint_null.R")
RNGkind("Mersenne-Twister","Inversion","Rejection")
a=read.csv("ipf/audit_per_cohort.csv")
S=read.csv("ipf/signatures.csv",colClasses="character")
G=strsplit(setNames(S$genes_hgnc,S$sig)," ")
REP=unique(a$heldout)
readco=function(n){
 X=as.matrix(read.csv(gzfile(file.path(mdir,paste0(n,".csv.gz"))),row.names=1,check.names=FALSE))
 l=read.csv(file.path(mdir,paste0(n,".labels.csv")),colClasses="character")
 stopifnot(identical(colnames(X),l$sample))
 prepare_cohort(X,as.integer(l$y))
}
co=lapply(setNames(REP,REP),readco)
runone=function(h,co){
 z=co[[h]];rn=rownames(z$R)
 sm=sapply(setdiff(names(co),h),function(n)co[[n]]$smd[rn])
 d=sign(rowMeans(sm,na.rm=TRUE));d[!is.finite(d)]=0
 pool=split(seq_along(rn),z$decile)
 one=function(g){
  u=g[d[g]>0];v=g[d[g]<0]
  if(!length(u)&&!length(v))return(NA_real_)
  m=if(length(u))colMeans(z$R[u,,drop=FALSE])else 0
  n=if(length(v))colMeans(z$R[v,,drop=FALSE])else 0
  auc_mw(m-n,z$y)
 }
 cache=new.env()
 ans=lapply(G,function(g){
  ids=match(intersect(g,rn),rn);key=paste(z$decile[ids],collapse="_")
  if(!exists(key,cache,inherits=FALSE)){
   set.seed(1)
   nul=replicate(1000,one(unique(vapply(z$decile[ids],function(k)sample(pool[[as.character(k)]],1),integer(1)))))
   assign(key,nul,cache)
  }
  list(auc=one(ids),nul=get(key,cache))
 })
 cat("scored",h,"\n");flush.console()
 ans
}
X=lapply(REP,runone,co=co);names(X)=REP
saveRDS(X,file.path(out,"precision.rds"))
dz=c("GSE150910","GSE231693","GSE110147","GSE48149")
Y=lapply(dz,function(h){ch=co;ch[[h]]=readco(paste0("dz_",h));runone(h,ch)});names(Y)=dz
saveRDS(Y,file.path(out,"other_diseases.rds"))
