"""Fetch GTEx v8 (eQTL Catalogue, ge) artery aorta/tibial cis-eQTL summary stats for GRCh38 regions via tabix.
Usage: python 22_fetch_eqtl_regions.py regions.tsv(chr,start38,end38) outdir"""
import sys, os, subprocess, time, pandas as pd
from concurrent.futures import ThreadPoolExecutor
DS={'aorta':'QTD000131','tibial':'QTD000141'}
E=(__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/raw/eqtlcat')
reg=pd.read_csv(sys.argv[1],sep='\t'); out=sys.argv[2]; os.makedirs(out,exist_ok=True)
def job(a):
    t,c,s,e=a; q=DS[t]; fn=f'{out}/{t}_{c}_{s}_{e}.tsv'
    if os.path.exists(fn+'.ok'): return 'skip'
    url=f'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000015/{q}/{q}.all.tsv.gz##idx##{E}/idx/{q}.all.tsv.gz.tbi'
    for k in range(8):
        with open(fn,'w') as fh: p=subprocess.run(['tabix',url,f'{c}:{s}-{e}'],stdout=fh,stderr=subprocess.PIPE,text=True)
        if p.returncode==0 and 'rror' not in p.stderr and 'fail' not in p.stderr.lower():
            open(fn+'.ok','w').write(str(sum(1 for _ in open(fn)))); return 'ok'
        time.sleep(15*(k+1))
    return 'FAIL '+fn
jobs=[(t,r.chr,int(r.start38),int(r.end38)) for r in reg.itertuples() for t in DS]
with ThreadPoolExecutor(4) as ex: res=list(ex.map(job,jobs))
print(pd.Series([x.split()[0] for x in res]).value_counts().to_dict()); print([x for x in res if x.startswith('FAIL')])
