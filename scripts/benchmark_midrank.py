"""Recalculate the archive-derived part of Table S12. No model execution."""
import sys
from pathlib import Path
import pandas as pd,numpy as np
from sklearn.metrics import roc_auc_score,average_precision_score
from scipy.stats import rankdata
def read(name):
 p,=list(Path(sys.argv[1]).rglob(name))
 return pd.read_csv(p,low_memory=False)
x=read('geneformer_deletion_goal_shift.csv').drop_duplicates("Gene_name").set_index("Gene_name")
g=read('gene_genetic_support.csv').drop_duplicates("symbol").set_index("symbol")
g=g[g.magma_z_aaagen.notna()]
u=x.index.intersection(g.index)
x=x.loc[u];h=g.loc[u].support_tier
assert len(x)==11504
rows=[]
bench=pd.read_csv("results/S12_fm_benchmark.csv")
for gold,y in {'strict':h=='strict','intermediate_or_strict':h.isin(['intermediate','strict']),'any_tier':h.isin(['intermediate','strict','loose'])}.items():
 for ranker,v in {'ISP_abs':x.Shift_to_goal_end.abs(),'ISP_signed':x.Shift_to_goal_end,'ISP_neglog10p':-np.log10(x.Goal_end_vs_random_pval.clip(lower=1e-300)),'Detection':x.N_Detections}.items():
  b=bench[(bench.gold==gold)&(bench.ranker==ranker)].iloc[0]
  n=y.sum(); assert n==b.n_pos
  auc=lambda how:(rankdata(v,method=how)[y].sum()-n*(n+1)/2)/(n*(len(y)-n))
  lo,mid,hi=map(auc,['min','average','max'])
  rows.append(dict(gold=gold,ranker=ranker,n_positive=n,n_genes=len(y),archived=b.auroc,midrank_auc=mid,absolute_difference=abs(b.auroc-mid)))
out=pd.DataFrame(rows)
print(out.round(6).to_string(index=False))
Path('derived').mkdir(exist_ok=True)
out.to_csv('derived/benchmark_midrank.csv',index=False)

# Replay the original seeded tie breaking and random permutations in script 09.
# For unavailable DE and expression scores consume the RNG calls only.
rng=np.random.default_rng(20261205)
dec=pd.qcut(x.N_Detections.rank(method='first'),10,labels=False).values
groups=[np.flatnonzero(dec==d) for d in range(10)]
verified=[]
for gold,y in {'strict':h=='strict','intermediate_or_strict':h.isin(['intermediate','strict']),'any_tier':h.isin(['intermediate','strict','loose'])}.items():
 n=int(y.sum());den=n*(len(x)-n);offset=n*(n+1)/2;yy=y.to_numpy()
 def stat(r):return (r[yy].sum()-offset)/den
 null=np.array([stat(rankdata(rng.random(len(x)))) for _ in range(2000)])
 for ranker,v in [('ISP_abs',x.Shift_to_goal_end.abs()),('ISP_signed',x.Shift_to_goal_end),('ISP_neglog10p',-np.log10(x.Goal_end_vs_random_pval.clip(lower=1e-300))),('DE_abs',None),('DE_up',None),('PB_abs',None),('Detection',x.N_Detections),('Mean_expr',None)]:
  jitter=rng.random(len(x))*1e-12
  if v is not None:
   a=v.to_numpy()+jitter
   r=rankdata(a)
   seed_auc=roc_auc_score(yy,a)
   sr=r.copy();ge=0
  for i in range(2000):
   for ix in groups:
    perm=rng.permutation(ix)
    if v is not None:sr[ix]=r[perm]
   if v is not None:
    u0=stat(sr)
    ge+=(roc_auc_score(yy,sr) if abs(u0-seed_auc)<1e-12 else u0)>=seed_auc
  if v is None:continue
  ref=bench[(bench.gold==gold)&(bench.ranker==ranker)].iloc[0]
  order=yy[np.argsort(-a)]
  prec=np.cumsum(order)/np.arange(1,len(x)+1)
  verified.append(dict(gold=gold,ranker=ranker,auroc=seed_auc,archive=ref.auroc,auprc_ratio=average_precision_score(yy,a)/yy.mean(),top100=order[:100].sum(),top500=order[:500].sum(),p_vs_random=(1+sum(null>=seed_auc))/2001,p_beyond_detection=(1+ge)/2001))
v=pd.DataFrame(verified)
v.to_csv('derived/benchmark_seeded.csv',index=False)
b=bench.set_index(['gold','ranker']).loc[v.set_index(['gold','ranker']).index]
print('Max absolute discrepancies')
for col in ['auroc','auprc_ratio','top100','top500','p_vs_random','p_beyond_detection']:
 print(col,abs(v[col].to_numpy()-b[col].to_numpy()).max())

