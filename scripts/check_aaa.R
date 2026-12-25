source("vendor/sigcalib/R/core.R")
dir.create("derived",showWarnings=FALSE)
p=commandArgs(TRUE)[1]
load_one=function(n){f=list.files(p,recursive=TRUE,full.names=TRUE);x=f[basename(f)==n];stopifnot(length(x)==1);readRDS(x)}

co=load_one("loco_cohorts_prepared.rds")
nl=load_one("matched_null_auc_B1000.rds")
print(names(co));print(names(co[[1]]));print(head(names(nl)));print(class(nl[[1]]));print(head(names(nl[[1]])));print(dim(nl[[1]]))
pc=lapply(co,function(z)prepare_cohort(z$X,z$y))
a=read.csv("results/audit_primary_loco.csv")
g=read.csv("meta/signature_genes_long.csv",colClasses="character")
g=subset(g, stage=="final"& hgnc_symbol!="" & hgnc_mapping!="ambiguous_alias")
G=lapply(split(g$hgnc_symbol,g$pmid),unique)
a$calc=mapply(function(k,h){v=G[[as.character(k)]];if(length(intersect(v,rownames(pc[[h]]$R)))<.5*length(v)) return(NA_real_); .score_heldout(v,pc,h)},a$sig_id,a$heldout)
print(c(length(G),nrow(a),sum(is.finite(a$calc)),max(abs(a$auc-a$calc),na.rm=TRUE),sum(xor(is.na(a$auc),is.na(a$calc)))))
write.csv(a[,c("sig_id","heldout","auc","calc")],"derived/AAA_AUC.csv",row.names=FALSE)

a$q_recomputed=mapply(function(k,h){u=nl[[as.character(k)]]$nul[,h];if(all(is.na(u)))NA_real_ else unname(quantile(u,.95,na.rm=TRUE))},a$sig_id,a$heldout)
a$effective_B=mapply(function(k,h)sum(is.finite(nl[[as.character(k)]]$nul[,h])),a$sig_id,a$heldout)
print(c(max(abs(a$q_recomputed-a$null_q95),na.rm=TRUE),sum(xor(is.na(a$q_recomputed),is.na(a$null_q95))),range(a$effective_B[is.finite(a$calc)])))
write.csv(a[,c("sig_id","heldout","auc","calc","null_q95","q_recomputed","effective_B")],"derived/AAA_AUC.csv",row.names=FALSE)
print(tapply(a$q_recomputed,a$heldout,median,na.rm=TRUE))
for (mode in 1:2) {
 t=subset(a,is.finite(calc)&external & if(mode==1) heldout %in% c("GSE57691","GSE232911") else q_recomputed<.999)
 y=tapply(t$calc>t$q_recomputed,t$sig_id,mean)
 print(c(nrow(t),length(y),sum(y>=.5),sum(y==1)))
}

stopifnot(sum(is.finite(a$calc))==622,all(is.na(a$calc)==is.na(a$auc)),max(abs(a$calc-a$auc),na.rm=TRUE)<1e-10,max(abs(a$q_recomputed-a$null_q95),na.rm=TRUE)<1e-10)
