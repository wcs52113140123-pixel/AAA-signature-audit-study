"""Prepare the additional expression matrices and scan sample overlap.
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
e2=lambda e:ens.get(str(e).split('.')[0])
def seq(n,m,symf,lab,don=None,sex=None,fpkm=False):
    if fpkm: g=collapse(m,{str(i):symf(i) for i in m.index}); g=np.log2(g+1)
    else: g=summ(m,symf)
    lab=np.array(lab); k=np.isin(lab,[0,1]); add(n,g.loc[:,k],lab[k],None if don is None else np.array(don)[k],None if sex is None else np.array(sex)[k])

for p in sorted(out.glob('GSE*.labels.csv')):
 n=p.name.split('.')[0]
 if n in ['GSE32537','GSE47460','GSE47460b','GSE15197','GSE92592','GSE124685','GSE173355']: continue
 g=pd.read_csv(out/(n+'.csv.gz'),index_col=0)
 CO[n]=(g,None,None)
import itertools
MAT={f:sm(f) for f in ['GSE32537','GSE47460-GPL14550','GSE15197']}
arr('GSE32537','GPL6244',lambda r:yy(r['final diagnosis']=='IPF/UIP',r['final diagnosis']=='control'),donor=lambda r:r.title[2:8],sexcol='gender')
MAT['GSE47460-GPL6480']=sm('GSE47460-GPL6480')
h47=lambda r:yy(any(str(v).endswith('UIP/IPF') for v in r.values),'Control' in str(r.get('disease state')))
arr('GSE47460-GPL14550','GPL14550',h47,donor=lambda r:r.title[2:8],sexcol='sex')
arr('GSE47460-GPL6480','GPL6480',h47,donor=lambda r:r.title[2:8],sexcol='sex')
arr('GSE15197','GPL6480',lambda r:yy(r.title.startswith('IPF'),r.title.startswith('control')))
m=pd.read_csv(D+'/GSE92592_gene.counts.txt.gz',sep='\t',index_col=0); M_=meta('GSE92592').set_index('title'); m=m[[c for c in m if c in M_.index]]; seq('GSE92592',m,lambda i:hs(str(i).split('.chr')[0]),[yy('Idio' in M_['disease state'][c],'Control' in M_['disease state'][c]) for c in m],[c[2:] for c in m])
m=pd.read_csv(D+'/GSE124685_FPKM_Matrix_84_samples.txt.gz',sep='\t'); m=m.set_index('gene_short_name'); M_=meta('GSE124685'); m=m[[c for c in m if c.startswith('GSM')]]; seq('GSE124685',m,hs,[yy(M_['disease state'][c]=='IPF','healthy' in M_['disease state'][c]) for c in m],[M_.title[c].split('.')[0] for c in m],fpkm=True)
m=pd.read_csv(D+'/GSE173355_RiboDeplete_Counts.txt.gz',sep=r'\s+',index_col=0); M_=meta('GSE173355'); tt=dict(zip(M_.title.str.replace('total RNA from ',''),M_.diagnosis)); norm=lambda c:c.replace('.','-'); print([c for c in m if norm(c) not in tt][:5]); seq('GSE173355',m,lambda i:hs(str(i).split('|')[5]) if '|' in str(i) else None,[yy(tt.get(norm(c))=='ipf',tt.get(norm(c))=='normal') for c in m])

for n,(m,y,s) in CO.items():
 if not (out/f'{n}.csv.gz').exists():
  m.round(5).to_csv(out/f'{n}.csv.gz')
  pd.DataFrame(dict(sample=m.columns,y=y.values,sex=(s.values if s is not None else ''))).to_csv(out/f'{n}.labels.csv',index=False)
def ids(k):return set(x[2:8] for x in H[k+'_series_matrix.txt.gz']['title'][0] if re.fullmatch(r'\d{6}',x[2:8]))
print('shared series',len(ids('GSE32537')&(ids('GSE47460-GPL14550')|ids('GSE47460-GPL6480'))))
rk={n:(v[0].rank()-.5)/len(v[0]) for n,v in CO.items()}
def pairscan(a,b,center=False):
    A,B=rk[a],rk[b]; g=A.index.intersection(B.index); A=A.loc[g].rank();B=B.loc[g].rank()
    if center: A=A.sub(A.mean(axis=1),axis=0);B=B.sub(B.mean(axis=1),axis=0)
    Az=(A-A.mean())/A.std(ddof=0);Bz=(B-B.mean())/B.std(ddof=0); r=Az.values.T@Bz.values/len(g)
    return pd.DataFrame(r,index=A.columns,columns=B.columns)
rows=[]
N=list(CO)
SC={}
for a,b in itertools.permutations(N,2):
    for cen in(False,True):
        r=pairscan(a,b,cen); SC[a,b,cen]=r; s=np.sort(r.values,1); best=r.columns[r.values.argmax(1)]; gap=s[:,-1]-s[:,-2]
        back=r.index[r.values.argmax(0)]; bm=dict(zip(r.columns,back))
        for x,p,q,mx in zip(r.index,best,gap,s[:,-1]): rows.append((a,b,cen,x,p,mx,q,bm[p]==x,x in set(r.columns),x==p))
O=pd.DataFrame(rows,columns='A B centred x partner r gap reciprocal truth correct'.split())
idc=['GSE32537','GSE47460','GSE47460b','GSE92592','GSE173355']
strip=lambda s:re.sub('^LTRC_XX','',s)
O['truth']=[ (strip(x) in {strip(c) for c in CO[b][0].columns}) if a in idc and b in idc and re.fullmatch(r'\d{6}',strip(x)) else None for a,b,x in zip(O.A,O.B,O.x)]
O['correct']=[strip(x)==strip(p) for x,p in zip(O.x,O.partner)]
o=O[O.truth.notna()&O.centred]
print(o.groupby(['A','B']).apply(lambda d:pd.Series(dict(shared=d.truth.sum(),n=len(d),hit=(d.correct&d.truth.astype(bool)).sum()))).query('shared>0'))
from scipy.stats import rankdata
for cen in(False,True):
    o=O[O.truth.notna()&(O.centred==cen)&(O.A<O.B)]; t=o.truth.astype(bool)
    print('centred',cen,'pairs',t.sum(),'of',len(t),'top-partner correct',round((o.correct[t]).mean(),3),'gap true median',round(o.gap[t].median(),4),'unshared',round(o.gap[~t].median(),4))
    for col in('gap','r'):
        rr=rankdata(o[col]); print('   AUC',col,round((rr[t].sum()-t.sum()*(t.sum()+1)/2)/(t.sum()*(~t).sum()),3))
# unlabelled pairs: how many samples show a large reciprocal gap
o=O[O.centred&(O.A<O.B)]; thr=np.quantile(O[O.centred&O.truth.eq(False)&(O.A<O.B)].gap,.99); print('thr',thr)
x=o[(o.gap>thr)&o.reciprocal].groupby(['A','B']).size(); nn=o.groupby(['A','B']).size(); q=pd.concat([x,nn],axis=1).fillna(0); q.columns=['flag','n']; q['frac']=q.flag/q.n; print(q.sort_values('frac',ascending=False).head(22))

O.to_csv(out/'overlap_scan.csv.gz',index=False)
u=O[O.centred & (O.A=="GSE124685") & (O.B=="GSE184316")]
ids={str(k).removeprefix("X") for k in CO["GSE184316"][0].columns}
u=u[u.x.isin(ids)]
v=O[O.centred & (O.A=="GSE10667") & (O.B=="GSE15197")]
lt=O[O.centred & O.truth.eq(True) & (O.A<O.B)]
counts=[(int(lt.correct.sum()),len(lt)),(int((u.x==u.partner.str.removeprefix("X")).sum()),len(u))]
print(counts,thr)
assert counts==[(48,97),(10,11)] and ((v.gap>thr)&v.reciprocal).sum()==15
