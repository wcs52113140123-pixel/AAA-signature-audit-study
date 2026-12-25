import gzip,urllib.request,sys,pathlib
G=pathlib.Path(sys.argv[1]);url="https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL14nnn/GPL14550/soft/GPL14550_family.soft.gz"
with urllib.request.urlopen(url,timeout=100) as r,gzip.open(r,'rt',errors='replace')as z:
 rows=[];inside=False
 for l in z:
  if l.startswith("!platform_table_begin"):inside=True;continue
  if l.startswith("!platform_table_end"):break
  if inside:rows.append(l)
assert len(rows)>10000
with gzip.open(G/'GPL14550.tab.gz','wt')as out:out.writelines(rows)
print(len(rows))
