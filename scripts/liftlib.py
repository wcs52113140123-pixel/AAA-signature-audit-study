import numpy as np
from pyliftover import LiftOver
CHAIN=(__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/raw/liftover/hg38ToHg19.over.chain.gz')
CHAIN19=(__import__("os").environ.get("AAA_AUDIT_ROOT", ".")+ '/raw/liftover/hg19ToHg38.over.chain.gz')
_lo=None
_lo19=None
def lift_chunk(args):
    """args=(chrom, positions 1-based). Returns (pos37 1-based or -1, plus-strand flag, chr37 list); unique mappings only."""
    global _lo
    if _lo is None: _lo=LiftOver(CHAIN)
    c,pos=args; out=np.full((len(pos),2),-1,dtype=np.int64); cc=[None]*len(pos)
    for i,p in enumerate(pos):
        r=_lo.convert_coordinate('chr'+str(c),int(p)-1)
        if r and len(r)==1:
            out[i,0]=r[0][1]+1; out[i,1]=1 if r[0][2]=='+' else 0; cc[i]=r[0][0].replace('chr','')
    return out,cc

def lift_chunk19(args):
    """hg19 -> hg38, same output layout as lift_chunk."""
    global _lo19
    if _lo19 is None: _lo19=LiftOver(CHAIN19)
    c,pos=args; out=np.full((len(pos),2),-1,dtype=np.int64); cc=[None]*len(pos)
    for i,p in enumerate(pos):
        r=_lo19.convert_coordinate('chr'+str(c),int(p)-1)
        if r and len(r)==1:
            out[i,0]=r[0][1]+1; out[i,1]=1 if r[0][2]=='+' else 0; cc[i]=r[0][0].replace('chr','')
    return out,cc
