"""Read numeric Geneformer result records from an author verification ZIP.
No pickle is deserialised. Only literal tokens, state labels and float opcodes are read.
"""
import sys,zipfile,re,hashlib,csv,io,math,statistics
from collections import Counter,defaultdict
from pickletools import genops
from pathlib import Path
import gzip
shifts=[]
z=zipfile.ZipFile(sys.argv[1])
base='verification_files/'
def read(x):return z.read(base+x)
def rows(x):return list(csv.DictReader(io.StringIO(read(x).decode('utf-8-sig')),delimiter='\t' if x.endswith('.tsv') else ','))
manifest=read('SHA256SUMS.txt').decode().splitlines()
for item in manifest:
 h,name=item.split(None,1)
 assert hashlib.sha256(read(name)).hexdigest()==h,name
print('Files checked',len(manifest))
stats=rows('geneformer/isp_stats/smc_delete_goal_shift.csv')
data=defaultdict(list)
gids=defaultdict(set)
batches=defaultdict(list)
out=[]
for name in z.namelist():
 if not name.endswith('.pickle'):continue
 m=re.search(r'_cell_embs_(\d+)batch(-?\d+)_raw.pickle$',name)
 assert m
 h,b=map(int,m.groups()); batches[h].append(b)
 state=None; token=None; observed=defaultdict(list)
 for op,arg,idx in genops(z.read(name)):
  if op.name=='SHORT_BINUNICODE' and arg in ('AAA','Control'):state=arg
  if op.name in ('BININT','BININT1','BININT2'):token=arg
  if op.name=='BINFLOAT':
   assert state and token is not None and math.isfinite(arg)
   observed[state].append(token)
   if state=='Control':
    data[token].append(arg)
    shifts.append((h,b,token,arg))
   token=None
 assert observed['AAA']==observed['Control']
 ids=observed['Control']
 assert len(ids)==len(set(ids)) and not gids[h].intersection(ids)
 gids[h].update(ids)
 out.append([h,b,len(ids),hashlib.sha256(z.read(name)).hexdigest()])
print('cell ids',len(batches),min(batches),max(batches),Counter(tuple(sorted(k))for k in batches.values()))
print('gene counts',len(stats),len(data),sum(len(x)for x in data.values()),sum(int(x['N_Detections'])for x in stats))
print('per cell',min(map(len,gids.values())),max(map(len,gids.values())))
match=0; dif=[]
for x in stats:
 g=int(x['Gene'])
 match+=len(data[g])==int(x['N_Detections'])
 if data[g]:dif.append(abs(statistics.mean(data[g])-float(x['Shift_to_goal_end'])))
print('match',match,'max',max(dif),'mean',statistics.mean(dif),'below 1e-9',sum(v<1e-9 for v in dif))
if len(sys.argv)>2:
 Path(sys.argv[2]).parent.mkdir(exist_ok=True,parents=True)
 with open(sys.argv[2],'w',newline='')as fp:
  w=csv.writer(fp);w.writerow(['cell_index','batch','n_gene_shifts','sha256']);w.writerows(sorted(out))


assert match==len(stats)==12611 and max(dif)<1e-12
if len(sys.argv)>3:
 Path(sys.argv[3]).parent.mkdir(exist_ok=True,parents=True)
 with gzip.open(sys.argv[3],'wt',newline='',encoding='utf8')as fp:
  w=csv.writer(fp,lineterminator='\n')
  w.writerow(['cell_index','batch','gene_token','shift_to_control'])
  w.writerows(sorted(shifts))
