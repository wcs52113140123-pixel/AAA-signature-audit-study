"""For GWAS Catalog harmonised pQTL files without a tabix index: parallel 8 MB Range download into memory,
decompress, keep rows within gene +/-500 kb (GRCh38). Usage: python 24_fetch_pqtl_fullfile.py jobs.tsv outdir"""
import sys, os, re, gzip, io, time, requests, pandas as pd
from concurrent.futures import ThreadPoolExecutor
FTP='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/'
CH=8*1024*1024
jobs=pd.read_csv(sys.argv[1],sep='\t'); out=sys.argv[2]; os.makedirs(out,exist_ok=True)
def bucket(acc):
    n=int(acc[4:]); lo=(n-1)//1000*1000+1; return f'GCST{lo:08d}-GCST{lo+999:08d}'
def req(method,url,**kw):
    for k in range(30):
        try:
            r=requests.request(method,url,timeout=300,**kw)
            if r.status_code in (200,206): return r
            if r.status_code==404: return None
        except Exception: pass
        time.sleep(min(60,5+5*k))
    raise RuntimeError('failed '+url)
def rng(url,a,b):
    for k in range(30):
        r=req('GET',url,headers={'Range':f'bytes={a}-{b}'})
        if r is not None and r.status_code==206 and len(r.content)==b-a+1: return r.content
        time.sleep(5)
    raise RuntimeError(f'range {a}-{b}')
def job(r):
    acc=r.accession; fn=f'{out}/{acc}_{r.symbol}.tsv'
    if os.path.exists(fn+'.ok'): return 'skip'
    d=f'{FTP}{bucket(acc)}/{acc}/harmonised/'; L=req('GET',d)
    hs=re.findall(r'href="([^"]+\.h\.tsv\.gz)"',L.text) if L is not None else []
    if not hs: return f'NOH {acc}'
    url=d+hs[0]; S=int(req('HEAD',url).headers['Content-Length'])
    with ThreadPoolExecutor(8) as ex: parts=list(ex.map(lambda a: rng(url,a,min(S-1,a+CH-1)),range(0,S,CH)))
    raw=gzip.decompress(b''.join(parts)).decode()
    lines=raw.split('\n'); hdr=lines[0].rstrip('\r').split('\t')
    ci=hdr.index('hm_chrom') if 'hm_chrom' in hdr else hdr.index('chromosome')
    pi=hdr.index('hm_pos') if 'hm_pos' in hdr else hdr.index('base_pair_location')
    c=str(r.chr); s=int(r.start38); e=int(r.end38); keep=[lines[0].rstrip('\r')]
    for l in lines[1:]:
        f=l.split('\t',max(ci,pi)+1)
        if len(f)>max(ci,pi) and f[ci]==c:
            try: p=int(float(f[pi]))
            except ValueError: continue
            if s<=p<=e: keep.append(l.rstrip('\r'))
    open(fn,'w').write('\n'.join(keep)+'\n'); open(fn+'.ok','w').write(f'{url}\t{S}\t{len(keep)-1}')
    return 'ok'
def safe(r):
    try: return job(r)
    except Exception as ex: return f'ERR {r.accession} {ex}'
with ThreadPoolExecutor(6) as ex: res=list(ex.map(safe,list(jobs.itertuples())))
print(pd.Series([x.split()[0] for x in res]).value_counts().to_dict()); print([x for x in res if x.split()[0] not in ('ok','skip')][:20])
