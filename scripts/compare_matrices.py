"""Compare a folder of study matrices to the original numeric snapshot."""
import sys,hashlib,gzip,csv
from pathlib import Path
def read_csv(f):
 with open(f,newline="")as fp:return list(csv.DictReader(fp))
d=Path(sys.argv[1])
diff=read_csv('ipf/matrix_differences.csv')
for r in read_csv("ipf/matrix_checksums.csv"):
 p=d/r["file"]
 b=(gzip.decompress(p.read_bytes())if p.suffix==".gz"else p.read_bytes()).replace(b"\r\n",b"\n")
 digest=lambda x:hashlib.sha256(x).hexdigest()
 if digest(b)==r['uncompressed_lf_sha256']:continue
 assert p.name=='GSE32537.csv.gz',p.name
 # Reconcile rounding in memory only, then require a match on every byte.
 lines=b.decode().splitlines(keepends=True)
 headers=lines[0].strip().split(',')
 idx,=[i for i,line in enumerate(lines)if line.startswith('DGAT1,')]
 a=lines[idx].split(',')
 for x in diff:
  j=headers.index(x['sample'])
  assert a[j]==x['public_reconstruction']
  a[j]=x['author_matrix']
 lines[idx]=','.join(a)
 assert digest(''.join(lines).encode())==r['uncompressed_lf_sha256']
 print('GSE32537 matches after accounting for three documented rounding differences')
print('All 46 inputs accounted for')
