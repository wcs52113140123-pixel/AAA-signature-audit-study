"""Build harmonised coloc inputs: AAAgen (lifted to GRCh38) vs GTEx v8 artery eQTL (eQTL Catalogue ge) and plasma pQTL.
Harmonisation on GRCh38 chr:pos:ref:alt; AAAgen beta flipped when alleles swapped. eQTL window: gene body +/-500kb (GENCODE v39)."""
import pandas as pd, numpy as np, glob, os, re
R=(__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ ''); G=f'{R}/processed/genetics'; W=f'{G}/work'; C=f'{G}/coloc'; os.makedirs(C,exist_ok=True)
AL=pd.read_parquet(f'{W}/aaagen_maf01_hg38.parquet',columns=['chr','pos38','r38','a38','Effectsize','Effectsize_SD','MAF']).rename(columns={'chr':'c','pos38':'p38'})
AL['c']=AL.c.astype(str)
gc=pd.read_csv(f'{W}/gencode_v39_genes.tsv',sep='\t',dtype={'chr38':str}); gcE=gc[gc.chr38!='Y'].drop_duplicates('ensg').set_index('ensg')
EQC=['molecular_trait_id','chromosome','position','ref','alt','variant','ma_samples','maf','pvalue','beta','se','type','ac','an','r2','molecular_trait_object_id','gene_id','median_tpm','rsid']
def harm(m,ref,alt):
    same=(m.a38==m[alt])&(m.r38==m[ref]); flip=(m.a38==m[ref])&(m.r38==m[alt]); k=same|flip
    m=m[k].copy(); m['beta1']=np.where(same[k],m.Effectsize,-m.Effectsize); return m
cov=[]
for t in ('aorta','tibial'):
    fs=[f for f in sorted(glob.glob(f'{R}/raw/eqtlcat/regions/{t}_*.tsv')+glob.glob(f'{R}/raw/eqtlcat/regions_extra/{t}_*.tsv')) if os.path.exists(f+'.ok')]
    e=pd.concat([pd.read_csv(f,sep='\t',header=None,names=EQC,usecols=['molecular_trait_id','chromosome','position','ref','alt','maf','beta','se','an','gene_id'],dtype={'chromosome':str}) for f in fs if os.path.getsize(f)>0])
    e=e[e.molecular_trait_id==e.gene_id].drop_duplicates(['gene_id','chromosome','position','ref','alt'])
    m=harm(e.merge(AL,left_on=['chromosome','position'],right_on=['c','p38']),'ref','alt')
    m['gs']=m.gene_id.map(gcE.start38); m['gend']=m.gene_id.map(gcE.end38)
    m=m[(m.position>=m.gs-500_000)&(m.position<=m.gend+500_000)]
    o=pd.DataFrame({'test_id':t+'|'+m.gene_id,'gene_id':m.gene_id,'snp':m.chromosome+':'+m.position.astype(str)+':'+m.ref+':'+m.alt,
        'beta1':m.beta1,'se1':m.Effectsize_SD,'maf1':m.MAF,'beta2':m.beta,'se2':m.se,'maf2':m.maf,'n2':(m.an/2).round()})
    o['n2']=o.groupby('test_id').n2.transform('max'); o.to_csv(f'{C}/coloc_input_eqtl_{t}.tsv.gz',sep='\t',index=False)
    cov.append(dict(source=f'GTEx_v8_artery_{t}',files=len(fs),genes_in_data=e.gene_id.nunique(),tests=o.test_id.nunique(),rows=len(o)))
# pQTL
pq=pd.read_csv(f'{R}/raw/pqtl/gwascatalog_pQTL_studies_from_PE_AUDIT.csv'); NMAP={a:int(re.search(r'([\d,]+)',str(n)).group(1).replace(',','')) for a,n in zip(pq.acc,pq.n)}
PMID=dict(zip(pq.acc,pq.pmid)); outs=[]; npq=0
for f in sorted(glob.glob(f'{R}/raw/pqtl/regions/*.tsv')):
    if not os.path.exists(f+'.ok'): continue
    acc,sym=os.path.basename(f)[:-4].split('_',1)
    d=pd.read_csv(f,sep='\t',dtype=str); d.columns=[c.strip() for c in d.columns]
    if len(d)==0: continue
    if 'hm_pos' in d.columns: x=pd.DataFrame({'chrom':d.hm_chrom,'pos':d.hm_pos,'oa':d.hm_other_allele,'ea':d.hm_effect_allele,'beta':d.hm_beta,'se':d.standard_error})
    else: x=pd.DataFrame({'chrom':d.chromosome,'pos':d.base_pair_location,'oa':d.other_allele.str.upper(),'ea':d.effect_allele.str.upper(),'beta':d.beta,'se':d.standard_error})
    for c in ('pos','beta','se'): x[c]=pd.to_numeric(x[c].astype(str).str.strip(),errors='coerce')
    x=x.dropna(subset=['pos','beta','se']); x['pos']=x.pos.astype(int); x['chrom']=x.chrom.astype(str)
    m=harm(x.merge(AL,left_on=['chrom','pos'],right_on=['c','p38']),'oa','ea'); npq+=1
    lab={29875488:'INTERVAL',35078996:'AGES'}.get(PMID.get(acc),'pQTL')
    outs.append(pd.DataFrame({'test_id':f'pqtl_{lab}|{acc}|{sym}','gene_id':sym,'snp':m.chrom+':'+m.pos.astype(str)+':'+m.oa+':'+m.ea,'beta1':m.beta1,'se1':m.Effectsize_SD,'maf1':m.MAF,
        'beta2':m.beta,'se2':m.se,'maf2':np.nan,'n2':NMAP.get(acc),'sdY':1.0}))
if outs:
    P=pd.concat(outs); P.to_csv(f'{C}/coloc_input_pqtl.tsv.gz',sep='\t',index=False)
    cov.append(dict(source='plasma_pQTL_INTERVAL_AGES',files=npq,genes_in_data=P.gene_id.nunique(),tests=P.test_id.nunique(),rows=len(P)))
pd.DataFrame(cov).to_csv(f'{C}/coloc_input_coverage.csv',index=False); print(pd.DataFrame(cov).to_string(index=False))
