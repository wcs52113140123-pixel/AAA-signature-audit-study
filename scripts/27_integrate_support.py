"""Integrate MAGMA (AAAgen, FinnGen), coloc (GTEx artery aorta/tibial eQTL; plasma pQTL) into gene_genetic_support.csv."""
import pandas as pd, numpy as np, os
R=(__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ ''); G=f'{R}/processed/genetics'; W=f'{G}/work'; C=f'{G}/coloc'
m=pd.read_csv(f'{G}/magma/magma_gene_results_merged.csv',low_memory=False)
E2E=pd.read_csv(f'{W}/ensg_entrez_map.tsv',sep='\t').set_index('ensg').entrez
S2E=dict(zip(m.symbol,m.entrez))
def best(df,prefix):
    df=df.sort_values('PP.H4',ascending=False).drop_duplicates('entrez')
    keep=df[['entrez','PP.H4','PP.H3','PP.H4_p12_5e6','nsnps','top_snp_H4','dir_at_topH4','qtl_min_p','gwas_min_p']+(['source_id'] if 'source_id' in df else [])].copy()
    keep.columns=['entrez']+[f'{prefix}_{c}' for c in keep.columns[1:]]; keep[f'{prefix}_tested']=True; return keep
for t in ('aorta','tibial'):
    f=f'{C}/coloc_results_eqtl_{t}.tsv'
    d=pd.read_csv(f,sep='\t'); d['entrez']=d.gene_id.map(E2E); d=d.dropna(subset=['entrez']); d['entrez']=d.entrez.astype(int)
    m=m.merge(best(d,f'coloc_{t}'),on='entrez',how='left')
f=f'{C}/coloc_results_pqtl.tsv'
if os.path.exists(f):
    d=pd.read_csv(f,sep='\t'); d['entrez']=d.gene_id.map(S2E); d=d.dropna(subset=['entrez']); d['entrez']=d.entrez.astype(int); d['source_id']=d.test_id.str.split('|').str[0].str.replace('pqtl_','')+':'+d.test_id.str.split('|').str[1]
    m=m.merge(best(d,'coloc_pqtl'),on='entrez',how='left')
for p in ('coloc_aorta','coloc_tibial','coloc_pqtl'):
    if f'{p}_tested' not in m: m[f'{p}_tested']=False; m[f'{p}_PP.H4']=np.nan
    m[f'{p}_tested']=m[f'{p}_tested'].fillna(False).astype(bool)
pqa=pd.read_csv(f'{W}/pqtl_jobs_bonf.tsv',sep='\t')
pq=pd.read_csv(f'{R}/raw/pqtl/gwascatalog_pQTL_studies_from_PE_AUDIT.csv')
m['eqtl_max_PPH4']=m[['coloc_aorta_PP.H4','coloc_tibial_PP.H4']].max(axis=1)
# methods
m['m_magma']=m.magma_bonf_aaagen
m['m_eqtl_coloc']=m.eqtl_max_PPH4>0.8
m['m_pqtl_coloc']=m['coloc_pqtl_PP.H4']>0.8
m['n_methods_supported']=m[['m_magma','m_eqtl_coloc','m_pqtl_coloc']].sum(axis=1)
m['replication_flag']=m.rep_magma_nominal.fillna(False)&m.rep_snp_dir.fillna(False)
m['genetically_supported']=(m.n_methods_supported>=2)&m.replication_flag
# sensitivity: replication defined at SNP level only (top AAAgen SNP concordant AND FinnGen P<0.05) OR gene-level MAGMA P<0.05 with concordant direction
m['replication_alt']=m.replication_flag|m.rep_snp_dir_nominal.fillna(False)
m['genetically_supported_altrep']=(m.n_methods_supported>=2)&m.replication_alt
m['lm_magma_fdr']=m.magma_fdr_aaagen<0.05; m['lm_eqtl']=m.eqtl_max_PPH4>0.5; m['lm_pqtl']=m['coloc_pqtl_PP.H4']>0.5
m['n_methods_loose']=m[['lm_magma_fdr','lm_eqtl','lm_pqtl']].sum(axis=1)
m['replication_loose']=m.rep_magma_nominal.fillna(False)|m.rep_snp_dir_nominal.fillna(False)
m['genetically_supported_loose']=(m.n_methods_loose>=1)&m.replication_loose
m['support_tier']=np.select([m.genetically_supported, m.m_magma&m.replication_flag, m.genetically_supported_loose],['strict','intermediate','loose'],'none')
cols=['symbol','entrez','chr','start37','stop37','magma_nsnps_aaagen','magma_z_aaagen','magma_p_aaagen','magma_fdr_aaagen','magma_bonf_aaagen','magma_p_floor_5e10',
 'magma_nsnps_finngen','magma_z_finngen','magma_p_finngen','magma_fdr_finngen','magma_bonf_finngen',
 'top_snp_aaagen','top_snp_effect_allele','top_snp_beta_aaagen','top_snp_p_aaagen','top_snp_beta_finngen','top_snp_p_finngen','top_snp_dir_concordant',
 'rep_magma_nominal','rep_snp_dir','rep_snp_dir_nominal']
for p in ('coloc_aorta','coloc_tibial','coloc_pqtl'):
    cols+=[c for c in m.columns if c.startswith(p)]
cols+=['eqtl_max_PPH4','m_magma','m_eqtl_coloc','m_pqtl_coloc','n_methods_supported','replication_flag','genetically_supported','replication_alt','genetically_supported_altrep',
       'lm_magma_fdr','lm_eqtl','lm_pqtl','n_methods_loose','replication_loose','genetically_supported_loose','support_tier']
m['pqtl_study_available']=m.symbol.isin(set(pqa.symbol)); cols.insert(cols.index('eqtl_max_PPH4'),'pqtl_study_available')
out=m[cols].sort_values(['genetically_supported','n_methods_supported','magma_p_aaagen'],ascending=[False,False,True])
out.to_csv(f'{G}/gene_genetic_support.csv',index=False)
print('genes',len(out)); print(out.support_tier.value_counts().to_dict())
print('n_methods dist',out.n_methods_supported.value_counts().sort_index().to_dict())
for c in ['m_magma','m_eqtl_coloc','m_pqtl_coloc','coloc_aorta_tested','coloc_tibial_tested','coloc_pqtl_tested','replication_flag','genetically_supported','genetically_supported_altrep','genetically_supported_loose']:
    print(c,int(out[c].sum()))
print(out[out.genetically_supported][['symbol','magma_p_aaagen','magma_p_finngen','coloc_aorta_PP.H4','coloc_tibial_PP.H4','coloc_pqtl_PP.H4','coloc_aorta_dir_at_topH4','coloc_tibial_dir_at_topH4','n_methods_supported']].to_string(index=False))
