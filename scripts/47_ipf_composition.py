
# 47_ipf_composition.py  unfitted composition baseline for the IPF audit (NNLS; reference = GSE136831 pseudobulk, depositors' cell-type labels)
import os,re,sys,numpy as np,pandas as pd
from scipy.optimize import nnls
from scipy.stats import norm
PB=sys.argv[1] if len(sys.argv)>1 else os.environ['ATLAS_PB']
z=np.load(PB); k=pd.Series(z['k']).str.split('|',expand=True); k.columns=['dz','donor','ct']; k['n']=z['n']; P=z['P']; sym=z['sym']
GR={'Alveolar epithelial':['ATI','ATII'],'Airway epithelial':['Basal','Ciliated','Club','Goblet','Aberrant_Basaloid','Ionocyte','PNEC'],'Mesenchymal':['Fibroblast','Myofibroblast','SMC','Pericyte','Mesothelial'],
 'Endothelial':['VE_Arterial','VE_Capillary_A','VE_Capillary_B','VE_Peribronchial','VE_Venous','Lymphatic'],'Myeloid':['Macrophage','Macrophage_Alveolar','cMonocyte','ncMonocyte','cDC1','cDC2','pDC','DC_Langerhans','DC_Mature'],'Lymphoid':['T','T_Cytotoxic','T_Regulatory','NK','ILC_A','ILC_B','B','B_Plasma'],'Mast':['Mast']}
m={c:g for g,v in GR.items() for c in v}; k['g']=k.ct.map(m); print('cell types without a group:',sorted(set(k.ct[k.g.isna()])))
use=(k.dz!='COPD')&k.g.notna(); key=(k.donor+'|'+k.g)[use]; u,ix=np.unique(key,return_inverse=True); Q=np.zeros((P.shape[0],len(u))); np.add.at(Q.T,ix,P[:,use.values].T); n=np.bincount(ix,weights=k.n[use]); 
keep=n>=20; Q=Q[:,keep]; u=u[keep]; cpm=pd.DataFrame(Q/Q.sum(0)*1e6,index=sym); cpm=cpm.groupby(level=0).sum(); g=np.array([x.split('|')[1] for x in u]); R=pd.DataFrame({t:cpm.loc[:,g==t].mean(axis=1) for t in GR}); print('donor profiles per group',pd.Series(g).value_counts().to_dict())
L=np.log2(R+1); mk=[]
for t in GR:
    o=L.drop(columns=t).max(axis=1); s=(L[t]-o)[L[t]>4].sort_values(ascending=False); mk+=list(s.index[:60][s.iloc[:60]>1])
print('markers',len(mk))
def auc(s,y):
    s=np.asarray(s,float); a,b=s[y==1],s[y==0]; V=(a[:,None]>b).astype(float)+.5*(a[:,None]==b); A=V.mean(); se=np.sqrt(V.mean(1).var(ddof=1)/len(a)+V.mean(0).var(ddof=1)/len(b)); return A,max(0,A-1.96*se),min(1,A+1.96*se)
rows=[];props=[]
A=pd.read_csv('ipf/audit_per_cohort.csv'); A=A[A.external]
for h in ['GSE150910','GSE184316','GSE10667','GSE110147','GSE24206','GSE21369','GSE48149','GSE213001','GSE134692','GSE52463','GSE199949','GSE231693','dz_GSE150910','dz_GSE231693','dz_GSE110147','dz_GSE48149']:
    X=pd.read_csv(f'ipf/matrices/{h}.csv.gz',index_col=0); y=pd.read_csv(f'ipf/matrices/{h}.labels.csv').y.values; X=2**X; gg=[x for x in mk if x in X.index]; B=R.loc[gg]; sc=1/np.maximum(B.max(axis=1).values,1e-9); M=B.values*sc[:,None]
    Xs=X.loc[gg].values; Xs=Xs/Xs.sum(0)*B.values.sum(0).mean(); W=np.array([nnls(M,Xs[:,j]*sc)[0] for j in range(Xs.shape[1])]); W=W/W.sum(1,keepdims=True); W=pd.DataFrame(W,columns=B.columns,index=X.columns); W['y']=y; W['cohort']=h; props.append(W)
    b=W['Alveolar epithelial']-W['Mesenchymal']; a=auc(-b,y); r=dict(cohort=h,n_ipf=(y==1).sum(),n_other=(y==0).sum(),markers=len(gg),auc=a[0],lo=a[1],hi=a[2],auc_alv=auc(-W['Alveolar epithelial'],y)[0],auc_mes=auc(W['Mesenchymal'],y)[0],auc_airway=auc(W['Airway epithelial'],y)[0])
    if not h.startswith('dz'):
        e=A[A.heldout==h]; r.update(sig_median=e.auc.median(),null_median=e.null_median.median(),n_sig=len(e),balance_above=(a[0]>e.auc).sum(),exceed=e.exceeds_null.sum())
    rows.append(r)
T=pd.DataFrame(rows); T.to_csv('ipf/composition_baseline.csv',index=False); pd.concat(props).to_csv('ipf/composition_fractions.csv'); print(T.round(3).to_string())
c=T[~T.cohort.str.startswith('dz')]; print('balance above signature AUC',c.balance_above.sum(),'of',c.n_sig.sum(),'| balance > median signature in',(c.auc>c.sig_median).sum(),'of',len(c))
print(pd.concat(props).query('not cohort.str.startswith("dz")',engine='python').groupby('y').mean(numeric_only=True).round(3).to_string())
