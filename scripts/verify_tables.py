"""From the study root, verify both colocalisation scopes and Fig. 6d."""
from pathlib import Path
from scipy.stats import spearmanr
import pandas as pd,numpy as np
p=Path('results')
cat=pd.read_csv(p/'colocalisation_mapped.csv')
tables=[]
for k,counts in [('aorta',(3608,29,18)),('tibial',(3477,20,15)),('pqtl',(72,5,5))]:
 name='coloc_results_'+('eqtl_'+k if k!='pqtl' else k)+'.tsv'
 a=pd.read_csv(p/'coloc'/name,sep='\t')
 hits=a[a['PP.H4']>.8].copy()
 c=cat[cat.source==k]
 assert a.gene_id.nunique()==len(a)
 assert (len(a),len(hits),len(c))==counts
 hits['source']=k
 # Check numerical linkage, not a replacement gene ID mapping.
 for i,z in hits.iterrows():
  q=c[np.isclose(c['PP.H4'],z['PP.H4'],rtol=0,atol=1e-12)]
  hits.loc[i,'n_matching_catalogue_values']=len(q)
 print(k,len(a),len(hits),len(c),hits.n_matching_catalogue_values.sum())
 tables.append(hits)
assert len(set(tables[0].gene_id)&set(tables[1].gene_id))==9
print('Shared, before mapping',len(set(tables[0].gene_id)&set(tables[1].gene_id)))
a,b=[pd.read_csv(p/'geneformer'/t/'smc_delete_goal_shift.csv') for t in ('harmonised','unharmonised')]
d=a.merge(b,on='Ensembl_ID',suffixes=('_primary','_comparison'))
assert len(d)==12397
x,y=d.Shift_to_goal_end_primary,d.Shift_to_goal_end_comparison
rho=spearmanr(x,y).statistic
r,s=x.rank(method='first'),y.rank(method='first')
print('Geneformer shared',len(d),'rho',rho)
ref=pd.read_csv(p/'figure_source_data/Figure6/fig6d_topk_overlap.csv')
q=np.array([((r<=k)&(s<=k)).sum()/k for k in ref.k])
print('top-k absolute difference',max(abs(ref.fraction_shared-q)),len(q))
assert len(a)==12611 and len(b)==12525 and len(ref)==60
assert round(rho,6)==.598801 and np.allclose(ref.fraction_shared,q)
manifest=pd.read_csv(p/'geneformer/shard_manifest.csv')
assert set(manifest.cell_index)==set(range(400)) and len(manifest)==800
assert manifest.n_gene_shifts.sum()==a.N_Detections.sum()==222313
print('Cell indices, shards, shifts',400,800,222313)


# Verify all primary aggregate shifts using only cell indices, gene tokens and scores.
obs=pd.read_csv(p/'geneformer'/'deletion_shifts.csv.gz',float_precision='round_trip')
assert not obs.duplicated(['cell_index','gene_token']).any()
n=obs.groupby(['cell_index','batch']).size()
assert n.equals(manifest.set_index(['cell_index','batch']).n_gene_shifts.sort_index())
agg=obs.groupby('gene_token').shift_to_control.agg(['size','mean']).sort_index()
expected=a.set_index('Gene').sort_index()
assert np.array_equal(agg.index,expected.index)
assert np.array_equal(agg['size'],expected.N_Detections)
assert np.allclose(agg['mean'],expected.Shift_to_goal_end,rtol=0,atol=1e-12)
print('Raw-to-aggregate shift agreement',len(agg),'maximum error',max(abs(agg['mean']-expected.Shift_to_goal_end)))
