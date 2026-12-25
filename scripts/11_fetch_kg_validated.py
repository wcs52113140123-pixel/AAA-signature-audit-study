"""Robust download of 1000G phase3 VCFs from EBI: 8 MB Range chunks (must be HTTP 206 with exact length),
then BGZF block-level CRC32/ISIZE validation; bad blocks are re-fetched and patched."""
import sys, os, struct, zlib, time, requests
from concurrent.futures import ThreadPoolExecutor
B='https://ftp.ebi.ac.uk/1000g/ftp/release/20130502/'
OUT=(__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/raw/kg1000/validated/'); os.makedirs(OUT,exist_ok=True)
CH=8*1024*1024
def size(f):
    for t in range(20):
        try:
            r=requests.head(B+f,timeout=60)
            if r.ok: return int(r.headers['Content-Length'])
        except Exception: pass
        time.sleep(5+5*t)
    raise RuntimeError('HEAD failed '+f)
def getrange(f,a,b):
    for t in range(30):
        try:
            r=requests.get(B+f,headers={'Range':f'bytes={a}-{b}'},timeout=300)
            if r.status_code==206 and len(r.content)==b-a+1: return r.content
        except Exception: pass
        time.sleep(min(60,3+3*t))
    raise RuntimeError(f'range failed {f} {a}-{b}')
def bgzf_bad(path):
    bad=[]; n=os.path.getsize(path)
    with open(path,'rb') as fh:
        off=0
        while off<n:
            fh.seek(off); h=fh.read(18)
            if len(h)<18 or h[:4]!=b'\x1f\x8b\x08\x04': return bad+[(off,None)]
            bsize=struct.unpack('<H',h[16:18])[0]+1
            fh.seek(off); blk=fh.read(bsize)
            try:
                data=zlib.decompress(blk[18:-8],-15)
                crc,isz=struct.unpack('<II',blk[-8:])
                if zlib.crc32(data)!=crc or len(data)!=isz: bad.append((off,bsize))
            except Exception: bad.append((off,bsize))
            off+=bsize
    return bad
def fetch(f,workers=16):
    S=size(f); p=OUT+f
    if not os.path.exists(p) or os.path.getsize(p)!=S:
        with open(p,'wb') as fh: fh.truncate(S)
        fd=os.open(p,os.O_WRONLY)
        def job(a):
            b=min(S-1,a+CH-1); os.pwrite(fd,getrange(f,a,b),a)
        with ThreadPoolExecutor(workers) as ex: list(ex.map(job,range(0,S,CH)))
        os.close(fd)
    for rnd in range(6):
        bad=bgzf_bad(p)
        print(f,'round',rnd,'bad blocks',len(bad),flush=True)
        if not bad: return f'{f} OK {S}'
        fd=os.open(p,os.O_WRONLY)
        for off,bs in bad:
            if bs is None:  # header broken: refetch next 8 MB region
                os.pwrite(fd,getrange(f,off,min(S-1,off+CH-1)),off)
            else:
                os.pwrite(fd,getrange(f,off,off+max(bs,65536)-1 if off+max(bs,65536)-1<S else S-1),off)
        os.close(fd)
    return f'{f} STILL BAD'
if __name__=='__main__':
    chrs=sys.argv[1:]
    if not chrs or not set(chrs).issubset({str(k) for k in range(1,23)}): raise SystemExit("Supply chromosome numbers from 1 to 22.")
    fs=[f'ALL.chr{c}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz' for c in chrs]
    with ThreadPoolExecutor(len(fs)) as ex:
        for r in ex.map(fetch,fs): print(r,flush=True)
