"""Merge MAGMA AAAgen/FinnGen gene results; FinnGen replication (gene-level nominal + top-SNP direction)."""
import pandas as pd, numpy as np
from scipy.stats import false_discovery_control as fdc, binomtest
R=(__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ ''); G=f'{R}/processed/genetics'; W=f'{G}/work'
rd=lambda f: pd.read_csv(f,sep=r'\s+')
ma=rd(f'{G}/magma/aaagen_genes.genes.out'); mf=rd(f'{G}/magma/finngen_genes.genes.out')
g37=pd.read_csv(f'{R}/raw/magma/NCBI37.3.gene.loc',sep='\t',header=None,names=['entrez','c','s','e','st','symbol'])
for d in (ma,mf): d['FDR']=fdc(d.P.values,method='bh')
ma['symbol']=ma.GENE.map(g37.set_index('entrez').symbol)
# SNP->gene and top AAAgen SNP per gene present in FinnGen
recs=[]
for l in open(f'{G}/magma/aaagen_35up10down.genes.annot'):
    if l.startswith('#'): continue
    x=l.rstrip('\n').split('\t'); recs+= [(int(x[0]),s) for s in x[2:]]
ann=pd.DataFrame(recs,columns=['GENE','SNP'])
A=pd.read_parquet(f'{W}/aaagen_maf01_rsid.parquet',columns=['SNP','alt','Effectsize','pvalue'])
F=pd.read_parquet(f'{W}/finngen_maf01_refmatched.parquet',columns=['SNP','r','a','beta','pval'])
J=ann.merge(A,on='SNP').merge(F,on='SNP')
J['fgb']=np.where(J.a==J.alt,J.beta,np.where(J.r==J.alt,-J.beta,np.nan)); J=J.dropna(subset=['fgb'])
gw=J[J.pvalue<5e-8].drop_duplicates('SNP'); conc_gw=(np.sign(gw.Effectsize)==np.sign(gw.fgb)).mean()
top=J.sort_values('pvalue').drop_duplicates('GENE')[['GENE','SNP','alt','Effectsize','pvalue','fgb','pval']]
top.columns=['GENE','top_snp_aaagen','top_snp_effect_allele','top_snp_beta_aaagen','top_snp_p_aaagen','top_snp_beta_finngen','top_snp_p_finngen']
top['top_snp_dir_concordant']=np.sign(top.top_snp_beta_aaagen)==np.sign(top.top_snp_beta_finngen)
m=ma[['GENE','symbol','CHR','START','STOP','NSNPS','ZSTAT','P','FDR']].rename(columns={'GENE':'entrez','CHR':'chr','START':'start37','STOP':'stop37','NSNPS':'magma_nsnps_aaagen','ZSTAT':'magma_z_aaagen','P':'magma_p_aaagen','FDR':'magma_fdr_aaagen'})
m=m.merge(mf[['GENE','NSNPS','ZSTAT','P','FDR']].rename(columns={'GENE':'entrez','NSNPS':'magma_nsnps_finngen','ZSTAT':'magma_z_finngen','P':'magma_p_finngen','FDR':'magma_fdr_finngen'}),on='entrez',how='left')
m=m.merge(top.rename(columns={'GENE':'entrez'}),on='entrez',how='left')
m['magma_bonf_aaagen']=m.magma_p_aaagen<0.05/len(ma)
m['magma_bonf_finngen']=m.magma_p_finngen<0.05/len(mf)
m['magma_p_floor_5e10']=m.magma_p_aaagen==5e-10
m['rep_magma_nominal']=m.magma_p_finngen<0.05
m['rep_snp_dir']=m.top_snp_dir_concordant.fillna(False).astype(bool)
m['rep_snp_dir_nominal']=m.rep_snp_dir&(m.top_snp_p_finngen<0.05)
m.to_csv(f'{G}/magma/magma_gene_results_merged.csv',index=False)
# summary
rows=[]
for lab,sel in [('AAAgen_Bonferroni',m.magma_bonf_aaagen),('AAAgen_FDR05',m.magma_fdr_aaagen<0.05),('AAAgen_P_gt_0.5_null',m.magma_p_aaagen>0.5)]:
    s=m[sel]; t=s.magma_p_finngen.notna().sum(); k=s.top_snp_dir_concordant.notna().sum()
    rows.append(dict(set=lab,n_genes=len(s),n_in_finngen=t,finngen_magma_p05=int(s.rep_magma_nominal.sum()),frac_p05=s.rep_magma_nominal.sum()/t,
        finngen_bonf=int(s.magma_bonf_finngen.sum()),topsnp_dir_concordant=int(s.rep_snp_dir.sum()),topsnp_tested=k,
        topsnp_dir_and_p05=int(s.rep_snp_dir_nominal.sum()),magma_p05_and_dir=int((s.rep_magma_nominal&s.rep_snp_dir).sum()),
        sign_test_p=binomtest(int(s.rep_snp_dir.sum()),k).pvalue if k else np.nan))
S=pd.DataFrame(rows); S.to_csv(f'{G}/magma/magma_replication_summary.csv',index=False)
print(S.to_string(index=False)); print('GW-sig SNP sign concordance',round(conc_gw,4),'n',len(gw))
print('AAAgen genes',len(ma),'Bonf',m.magma_bonf_aaagen.sum(),'FDR',(m.magma_fdr_aaagen<0.05).sum(),'floor5e-10',m.magma_p_floor_5e10.sum())
print('FinnGen genes',len(mf),'Bonf',(mf.P<0.05/len(mf)).sum(),'FDR',(mf.FDR<0.05).sum())
