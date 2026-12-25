"""Fetch GWAS Catalog harmonised plasma pQTL (INTERVAL Sun 2018; AGES Gudjonsson 2022) for gene +/-500kb (GRCh38) via tabix.
Usage: python 23_fetch_pqtl_regions.py jobs.tsv(accession,symbol,chr,start38,end38) outdir"""
import sys, os, re, zlib, subprocess, time, requests, pandas as pd
from concurrent.futures import ThreadPoolExecutor
FTP='https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/'
jobs=pd.read_csv(sys.argv[1],sep='\t'); out=sys.argv[2]; os.makedirs(out+'/idx',exist_ok=True)
def get(url,**kw):
    for k in range(8):
        try:
            r=requests.get(url,timeout=120,**kw)
            if r.status_code in (200,206): return r
            if r.status_code==404: return None
        except Exception: pass
        time.sleep(10*(k+1))
    return None
def bucket(acc):
    n=int(acc[4:]); lo=(n-1)//1000*1000+1; return f'GCST{lo:08d}-GCST{lo+999:08d}'
def job(r):
    acc=r.accession; fn=f'{out}/{acc}_{r.symbol}.tsv'
    if os.path.exists(fn+'.ok'): return 'skip'
    d=f'{FTP}{bucket(acc)}/{acc}/harmonised/'; L=get(d)
    if L is None: return f'NODIR {acc}'
    hs=[h for h in re.findall(r'href="([^"]+\.h\.tsv\.gz)"',L.text)]
    if not hs: return f'NOH {acc}'
    url=d+hs[0]; tbi=f'{out}/idx/{hs[0]}.tbi'
    if not os.path.exists(tbi):
        S=None
        for k in range(8):
            try:
                h=requests.head(url+'.tbi',timeout=60)
                if h.status_code==200: S=int(h.headers['Content-Length']); break
                if h.status_code==404: return f'NOTBI {acc}'
            except Exception: pass
            time.sleep(10*(k+1))
        if S is None: return f'HEADFAIL {acc}'
        for k in range(6):
            t=get(url+'.tbi')
            if t is not None and len(t.content)==S: open(tbi,'wb').write(t.content); break
        else: return f'TBIFAIL {acc}'
    hb=get(url,headers={'Range':'bytes=0-131071'})
    if hb is None: return f'HDRFAIL {acc}'
    raw=zlib.decompressobj(31).decompress(hb.content); header=raw.split(b'\n')[0].decode().rstrip('\r')
    for k in range(6):
        with open(fn,'w') as fh:
            fh.write(header+'\n'); fh.flush()
            p=subprocess.run(['tabix',f'{url}##idx##{tbi}',f'{r.chr}:{int(r.start38)}-{int(r.end38)}'],stdout=fh,stderr=subprocess.PIPE,text=True)
        if p.returncode==0 and 'rror' not in p.stderr and 'fail' not in p.stderr.lower():
            open(fn+'.ok','w').write(url); return 'ok'
        time.sleep(15*(k+1))
    return f'FAIL {acc}'
def safe(r):
    try: return job(r)
    except Exception as e: return f'ERR {r.accession} {type(e).__name__}'
with ThreadPoolExecutor(4) as ex: res=list(ex.map(safe,[r for r in jobs.itertuples()]))
print(pd.Series([x.split()[0] for x in res]).value_counts().to_dict()); print([x for x in res if x.split()[0] not in ('ok','skip')][:30])
