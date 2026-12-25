"""Prepare the 12 representative cohorts and the four diseased-control contrasts.
Run from project root after ipf_get.py. Literature eligibility is frozen by PMID.
"""
import csv,os,sys,gzip,collections,re,json,hashlib
from pathlib import Path
import pandas as pd,numpy as np
G=Path(sys.argv[1]) if len(sys.argv)>1 else Path('ipf/cache')
out=Path(sys.argv[2]) if len(sys.argv)>2 else Path('ipf/matrices')
out.mkdir(parents=True,exist_ok=True)
C=D=str(G)
H={}
for p in sorted(G.glob('*_series_matrix.txt.gz')):
    hd=collections.defaultdict(list)
    with gzip.open(p,'rt',errors='replace') as fh:
        for line in fh:
            if line.startswith('!series_matrix_table_begin'): break
            if line.startswith('!Sample_'):
                key,*v=line.rstrip('\n').split('\t')
                hd[key[8:]].append([x.strip('"') for x in v])
    H[p.name]=dict(hd)
rows=[];inn=False
with gzip.open(G/'GPL16221_family.soft.gz','rt',errors='replace') as fh:
    for l in fh:
        if l.startswith('!platform_table_begin'): inn=True; continue
        if l.startswith('!platform_table_end'): break
        if inn: rows.append(l)
with gzip.open(G/'GPL16221.tab.gz','wt') as fh:fh.writelines(rows)
with (out/'inputs_sha256.csv').open('w',newline='')as fp:
    w=csv.writer(fp);w.writerow(['file','sha256'])
    for p in sorted(G.glob('*.gz')):
        if p.name!='GPL16221.tab.gz':w.writerow([p.name,hashlib.sha256(p.read_bytes()).hexdigest()])
def sm(f):
    p=f'{C}/{f}_series_matrix.txt.gz'
    with gzip.open(p,'rt',errors='replace') as fh:
        for n,l in enumerate(fh):
            if l.startswith('!series_matrix_table_begin'): break
    return pd.read_csv(p,sep='\t',skiprows=n+1,index_col=0,comment='!',low_memory=False)
MAT={f:sm(f) for f in ['GSE110147','GSE24206','GSE10667','GSE21369','GSE48149']}
gi=pd.read_csv(D+'/gene_info.gz',sep='\t',dtype=str,usecols=['GeneID','Symbol','Synonyms','dbXrefs','type_of_gene','Symbol_from_nomenclature_authority'])
gi=gi[gi.Symbol_from_nomenclature_authority!='-']; cur=set(gi.Symbol); e2s=dict(zip(gi.GeneID,gi.Symbol))
ens={}; al=collections.defaultdict(set)
for s,sy,x in zip(gi.Symbol,gi.Synonyms,gi.dbXrefs):
    for a in sy.split('|'):
        if a!='-': al[a].add(s)
    for e in re.findall(r'ENSG\d+',x): ens[e]=s
al={a:next(iter(v)) for a,v in al.items() if len(v)==1 and a not in cur}
def hs(x):
    x=str(x).strip(); return x if x in cur else al.get(x) or al.get(x.upper())
def fam_annot(p):
    if p in('GPL14550','GPL16221'):
        t=pd.read_csv(f'{D}/{p}.tab.gz',sep='\t',dtype=str); 
        return dict(zip(t.ID, [hs(s) for s in t['GENE_SYMBOL' if p=='GPL14550' else 'Symbol']]))
    with gzip.open(f'{D}/{p}.annot.gz','rt',errors='replace') as fh:
        for n,l in enumerate(fh):
            if l.startswith('!platform_table_begin'): break
    t=pd.read_csv(f'{D}/{p}.annot.gz',sep='\t',skiprows=n+1,dtype=str,low_memory=False)
    out={}
    for i,s,g in zip(t['ID'],t['Gene symbol'],t['Gene ID']):
        if pd.isna(s) or '///' in str(s): continue
        out[str(i)]=e2s.get(str(g)) or hs(s)
    return out
def collapse(m,sym):
    m=m.copy(); m.index=[sym.get(str(i)) for i in m.index]; m=m[[i is not None and i==i for i in m.index]].astype(float)
    o=m.mean(axis=1).values.argsort()[::-1]; m=m.iloc[o]; return m[~m.index.duplicated()].sort_index()
def summ(m,symf):  # counts: sum per symbol, log2 CPM+1
    m=m.copy(); m.index=[symf(i) for i in m.index]; m=m[[i is not None for i in m.index]].astype(float); m=m.groupby(level=0).sum()
    return np.log2(m/m.sum()*1e6+1)
CO={}  # name -> (matrix gene x donor, y Series, sex)
def add(n,m,lab,don=None,sex=None):
    lab=pd.Series(lab,index=m.columns); k=lab.isin([0,1]); m=m.loc[:,k.values]; lab=lab[k]
    d=pd.Series(don,index=lab.index if don is not None and len(don)==len(lab) else None) if don is not None else pd.Series(m.columns,index=m.columns)
    g=m.T.groupby(d.values).mean().T; y=pd.Series(lab.values,index=d.values).groupby(level=0).first().loc[g.columns]
    sx=pd.Series(np.array(sex)[k.values],index=d.values).groupby(level=0).first().loc[g.columns] if sex is not None else None
    g=g[g.var(axis=1)>0]; CO[n]=(g,y.astype(int),sx); print(n,g.shape,'IPF',int((y==1).sum()),'control',int((y==0).sum()))
def meta(f): 
    h=H[f+'_series_matrix.txt.gz']; n=len(h['geo_accession'][0]); r=[dict(title=h['title'][0][i],src=h['source_name_ch1'][0][i]) for i in range(n)]
    for c in h.get('characteristics_ch1',[]):
        for i,x in enumerate(c):
            k,_,v=x.partition(': '); 
            if v: r[i][k.lower()]=v
    return pd.DataFrame(r,index=h['geo_accession'][0])
def arr(f,p,lab,log=False,donor=None,sexcol=None):
    m=MAT[f]; m=np.log2(m.clip(lower=1)) if log else m; g=collapse(m,fam_annot(p)); M_=meta(f).loc[g.columns]; l=M_.apply(lab,axis=1)
    k=l.isin([0,1]); g=g.loc[:,k]; add(f.split('-')[0] if f!='GSE47460-GPL6480' else 'GSE47460b',g,l[k].values,None if donor is None else M_[k].apply(donor,axis=1).values, M_[k][sexcol].values if sexcol else None)
yy=lambda a,b:(1 if a else 0 if b else -1)
arr('GSE110147','GPL6244',lambda r:yy(r['disease state']=='Idiopathic pulmonary fibrosis','Normal' in r['disease state']))
h24=H['GSE24206_series_matrix.txt.gz']; dn=dict(zip(h24['geo_accession'][0],[re.sub('[UL]$','',x) for x in h24['description'][0]]))
arr('GSE24206','GPL570',lambda r:yy('IPF' in r.phenotype or 'fibrosis' in r.phenotype,r.phenotype=='healthy'),donor=lambda r:dn[r.name])
arr('GSE10667','GPL4133',lambda r:yy(r.title[:3] in('UIP','AEx'),r.title.startswith('control')),log=True)
arr('GSE21369','GPL570',lambda r:yy(r.diagnosis=='UIP/IPF',r.diagnosis=='Normal'))
arr('GSE48149','GPL16221',lambda r:yy(r.src=='IPF',r.src=='NL'),log=True)
e2=lambda e:ens.get(str(e).split('.')[0])
def seq(n,m,symf,lab,don=None,sex=None,fpkm=False):
    if fpkm: g=collapse(m,{str(i):symf(i) for i in m.index}); g=np.log2(g+1)
    else: g=summ(m,symf)
    lab=np.array(lab); k=np.isin(lab,[0,1]); add(n,g.loc[:,k],lab[k],None if don is None else np.array(don)[k],None if sex is None else np.array(sex)[k])
def sxmap(f,key,col): M_=meta(f); return dict(zip(key(M_),M_[col]))
m=pd.read_csv(D+'/GSE150910_gene-level_count_file.csv.gz',index_col=0); s=sxmap('GSE150910',lambda M_:M_.title,'sex'); seq('GSE150910',m,hs,[yy(c.startswith('ipf'),c.startswith('control')) for c in m],sex=[s.get(c) for c in m])
m=pd.read_csv(D+'/GSE213001_Entrez-IDs-Lung-IPF-GRCh38-p12-raw_counts.csv.gz',index_col=0); M_=meta('GSE213001').set_index('title'); print(set(m.columns)-set(M_.index)); seq('GSE213001',m,e2,[yy(M_.diagnosis.get(c)=='IPF',M_.diagnosis.get(c)=='NDC') for c in m],[M_.donorid.get(c) for c in m],[M_.gender.get(c) for c in m])
m=pd.read_csv(D+'/GSE134692_raw_counts.txt.gz',sep='\t',index_col=0); d=pd.read_csv(D+'/GSE134692_design.txt.gz',sep='\t').set_index('sample_id'); seq('GSE134692',m,e2,[yy(d.DiseaseStatus[c]=='IPF',d.DiseaseStatus[c]=='Normal') for c in m],sex=[d.gender[c] for c in m]); BATCH134=d.Batch.to_dict()
m=pd.read_csv(D+'/GSE52463_genes.txt.gz',sep='\t',index_col=0); seq('GSE52463',m,e2,[int(c.startswith('IPF')) for c in m])
m=pd.read_csv(D+'/GSE199949_raw.counts.txt.gz',sep='\t',index_col=0,low_memory=False); M_=meta('GSE199949').set_index('title'); m=m[[c for c in m if c in M_.index]]; seq('GSE199949',m,e2,[yy(M_.diagnosis[c]=='IPF',M_.diagnosis[c]=='Donor') for c in m],[M_.subject[c] for c in m],[M_.sex[c] for c in m])
m=pd.read_csv(D+'/GSE184316_fHP_Txome_FPKM_RNAseq.csv.gz',index_col=0); M_=meta('GSE184316').set_index('title'); seq('GSE184316',m,hs,[yy(c.endswith('_IPF'),c.endswith('_CTRL')) for c in m],[c.split('_')[0] for c in m],[M_.gender.get(c) for c in m],fpkm=True)
m=pd.read_csv(D+'/GSE231693_count.tsv.gz',sep='\t',index_col=0); seq('GSE231693',m,e2,[yy(c.startswith('IPF'),c.startswith('Normal')) for c in m])
g52=set(H['GSE52463_series_matrix.txt.gz']['title'][0]); a,b_,c_=CO['GSE52463']; k=[x for x in a if x in g52]; CO['GSE52463']=(a[k],b_[k],None)
for n,(m,y,s) in CO.items():
    m.round(5).to_csv(f'{out}/{n}.csv.gz'); pd.DataFrame(dict(sample=m.columns,y=y.values,sex=(s.values if s is not None else ''))).to_csv(f'{out}/{n}.labels.csv',index=False)
gi=pd.read_csv(D+'/gene_info.gz',sep='\t',dtype=str,usecols=['GeneID','Symbol','Synonyms','dbXrefs','Symbol_from_nomenclature_authority']); gi=gi[gi.Symbol_from_nomenclature_authority!='-']; cur=set(gi.Symbol); e2s=dict(zip(gi.GeneID,gi.Symbol)); ens={}; al=collections.defaultdict(set)
for s,sy,x in zip(gi.Symbol,gi.Synonyms,gi.dbXrefs):
    for a in sy.split('|'):
        if a!='-': al[a].add(s)
    for e in re.findall(r'ENSG\d+',x): ens[e]=s
al={a:next(iter(v)) for a,v in al.items() if len(v)==1 and a not in cur}
hs=lambda x:(str(x) if str(x) in cur else al.get(str(x)) or al.get(str(x).upper()))
def summ(m,f):
    m=m.copy(); m.index=[f(i) for i in m.index]; m=m[[i is not None for i in m.index]].astype(float).groupby(level=0).sum(); return np.log2(m/m.sum()*1e6+1)
def col(m,sym):
    m=m.copy(); m.index=[sym.get(str(i)) for i in m.index]; m=m[[isinstance(i,str) for i in m.index]].astype(float); m=m.iloc[m.mean(axis=1).values.argsort()[::-1]]; return m[~m.index.duplicated()].sort_index()
def sm(f):
    p=f'{D}/{f}_series_matrix.txt.gz'
    with gzip.open(p,'rt',errors='replace') as fh:
        for n,l in enumerate(fh):
            if l.startswith('!series_matrix_table_begin'): break
    return pd.read_csv(p,sep='\t',skiprows=n+1,index_col=0,comment='!',low_memory=False)
def save(n,g,y,what):
    k=np.isin(y,[0,1]); g=g.loc[:,k]; y=np.array(y)[k]; g=g[g.var(axis=1)>0]; g.round(5).to_csv(f'{out}/dz_{n}.csv.gz'); pd.DataFrame(dict(sample=g.columns,y=y,sex='')).to_csv(f'{out}/dz_{n}.labels.csv',index=False); print(n,what,g.shape,(y==1).sum(),(y==0).sum())
m=pd.read_csv(D+'/GSE150910_gene-level_count_file.csv.gz',index_col=0); save('GSE150910',summ(m,hs),[1 if c.startswith('ipf') else 0 if c.startswith('chp') else -1 for c in m],'IPF vs CHP')
m=pd.read_csv(D+'/GSE231693_count.tsv.gz',sep='\t',index_col=0); save('GSE231693',summ(m,lambda e:ens.get(str(e).split('.')[0])),[1 if c.startswith('IPF') else 0 if c.startswith('SSc') else -1 for c in m],'IPF vs SSc-ILD')
with gzip.open(f'{D}/GPL6244.annot.gz','rt',errors='replace') as fh:
    for n,l in enumerate(fh):
        if l.startswith('!platform_table_begin'): break
t=pd.read_csv(f'{D}/GPL6244.annot.gz',sep='\t',skiprows=n+1,dtype=str,low_memory=False); a={str(i):(e2s.get(str(g)) or hs(s)) for i,s,g in zip(t['ID'],t['Gene symbol'],t['Gene ID']) if isinstance(s,str) and '///' not in s}
h=H['GSE110147_series_matrix.txt.gz']; ds=dict(zip(h['geo_accession'][0],h['characteristics_ch1'][0])); m=sm('GSE110147'); save('GSE110147',col(m,a),[1 if ds[c].endswith('Idiopathic pulmonary fibrosis') else 0 if 'Non-specific' in ds[c] else -1 for c in m],'IPF vs NSIP')
t=pd.read_csv(f'{D}/GPL16221.tab.gz',sep='\t',dtype=str); a=dict(zip(t.ID,[hs(s) for s in t.Symbol])); h=H['GSE48149_series_matrix.txt.gz']; ds=dict(zip(h['geo_accession'][0],h['source_name_ch1'][0])); m=np.log2(sm('GSE48149').clip(lower=1)); save('GSE48149',col(m,a),[1 if ds[c]=='IPF' else 0 if ds[c].replace('-',' ')=='SSc PF' else -1 for c in m],'IPF vs SSc-PF')

assert len(CO)==12
