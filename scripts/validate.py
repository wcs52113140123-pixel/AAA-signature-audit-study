"""Run from the project root. Pass an extracted AAA Zenodo directory for archive checks."""
import csv,sys,math,statistics as st
from pathlib import Path
from collections import Counter
def read(n):
 with open(n,encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def unique(rows,key):
 d={x[key]:x for x in rows}
 assert len(d)==len(rows)
 return d
for n,count in [('meta/signature_atlas_full.csv',248),('ipf/screening.csv',295)]:
 a=unique(read(n),'pmid')
 assert len(a)==count and all(x['final_author_reviewed']=='yes' for x in a.values())
s=unique(read('ipf/signatures.csv'),'sig')
assert {x['pmid']for x in s.values()}=={p for p in a if a[p]['eligible'].lower()=='yes'}
print('Final author review',248,295)
A=read('results/recomputed_auc.csv')
ok=[r for r in A if r['calc']!='NA']
assert len(A)==624 and len(ok)==622 and all(abs(float(x['calc'])-float(x['auc']))<1e-10 and abs(float(x['q_recomputed'])-float(x['null_q95']))<1e-10 for x in ok)
x=[r for r in ok if r['heldout']=='GSE202267']
assert len(x)==102 and sum(float(r['q_recomputed'])==1 for r in x)==101
print('AAA finite comparisons',len(ok))
Q=read('ipf/audit_per_cohort.csv')
assert len(Q)==1080 and len({(r['heldout'],r['sig']) for r in Q})==1080
E=[x for x in Q if x['external']=='TRUE']
P=read('ipf/composition_fractions.csv')
N=0
for q in read('ipf/composition_baseline.csv'):
 h=q['cohort']
 a,b=[[float(x['Mesenchymal'])-float(x['Alveolar epithelial']) for x in P if x['cohort']==h and x['y']==v] for v in ['1','0']]
 V=[[float(i>j)+.5*(i==j) for j in b] for i in a]
 mu=st.mean(map(st.mean,V))
 se=math.sqrt(st.variance(map(st.mean,V))/len(a)+st.variance(map(st.mean,zip(*V)))/len(b))
 assert max(abs(q0-float(q[k])) for k,q0 in zip(['auc','lo','hi'],[mu,max(0,mu-1.96*se),min(1,mu+1.96*se)]))<1e-10,h
 N+=sum(mu>float(x['auc']) for x in E if x['heldout']==h)
assert N==617 and len(E)==971
print('IPF composition and confidence limits verified. External wins',N,len(E))
for rule,row in zip(['lenient','strict'],read('ipf/sensitivity_joint_null.csv')[14:16]):
 k='L' if rule=='lenient' else 'S'
 v=[int(r[k]) for r in read('ipf/min8_counts.csv')]
 n=sum(int(r['min8_8_'+rule]) for r in read('ipf/replication_comparisons.csv'))
 assert len(v)==1000 and n==int(row['observed']) and st.mean(v)==float(row['expected']) and abs((1+sum(x>=n for x in v))/1001-float(row['P']))<1e-12
 print(rule,n,st.mean(v))
if len(sys.argv)>1:
 def find(n):
  p,=list(Path(sys.argv[1]).rglob(n))
  return read(p)
 g=find('gene_genetic_support.csv')
 assert len(g)==18329 and Counter(r['support_tier']for r in g)=={'none':17723,'loose':434,'intermediate':161,'strict':11}
 H=[]
 for t,total,n in [('aorta',2517,18),('tibial',2493,15),('pqtl',72,5)]:
  key='coloc_'+t+'_PP.H4'
  valid=[r for r in g if r[key] not in ('','NA','nan')]
  hits={r['entrez'] for r in valid if float(r[key])>.8}
  assert len(valid)==total and len(hits)==n and hits=={r['entrez'] for r in read('results/colocalisation_mapped.csv') if r['source']==t}
  H.append(hits)
 assert len(H[0]&H[1])==6
 nominal=[r for r in g if r['magma_bonf_aaagen']=='True' and r['rep_magma_nominal']=='True']
 assert len(nominal)==174 and {r['symbol']for r in nominal if r['top_snp_dir_concordant']!='True'}=={'APOB','VEGFA'}
 print('Mapped colocalisation 18, 15, 5. Arterial union',len(H[0]|H[1]))
 genes=find('geneformer_deletion_goal_shift.csv')
 plot=read('results/figure_source_data/Figure6/fig6b_volcano.csv')
 assert len(genes)==len(plot)==12611
 assert sorted((r['Gene_name'],round(10000*float(r['Shift_to_goal_end']),7)) for r in genes)==sorted((r['Gene_name'],round(float(r['x']),7)) for r in plot)
 print('Geneformer shifts checked',len(plot),'Maximum detections per gene',max(int(r['N_Detections'])for r in genes))
 print('Aggregate data cannot identify the number of distinct perturbed cells.')

