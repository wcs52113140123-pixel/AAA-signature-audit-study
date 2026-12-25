from pathlib import Path
import urllib.request,concurrent.futures,gzip,sys,time,hashlib,os,collections,json
G=Path(sys.argv[1]) if len(sys.argv)>1 else Path('ipf/cache')
G.mkdir(exist_ok=True,parents=True)
rep='GSE110147 GSE10667 GSE24206 GSE21369 GSE48149 GSE150910 GSE213001 GSE52463 GSE199949 GSE184316'.split()
sup='GSE150910_gene-level_count_file.csv.gz GSE213001_Entrez-IDs-Lung-IPF-GRCh38-p12-raw_counts.csv.gz GSE134692_raw_counts.txt.gz GSE134692_design.txt.gz GSE52463_genes.txt.gz GSE199949_raw.counts.txt.gz GSE184316_fHP_Txome_FPKM_RNAseq.csv.gz GSE231693_count.tsv.gz'.split()
base='https://ftp.ncbi.nlm.nih.gov/'
urls={'gene_info.gz':base+'gene/DATA/GENE_INFO/Mammalia/Homo_sapiens.gene_info.gz'}
for g in rep:
 f=g+'_series_matrix.txt.gz';urls[f]=base+f'geo/series/{g[:-3]}nnn/{g}/matrix/{f}'
for f in sup:
 g=f.split('_')[0];urls[f]=base+f'geo/series/{g[:-3]}nnn/{g}/suppl/{f}'
for p in ['GPL6244','GPL570','GPL4133','GPL16221']:
 f=p+('_family.soft.gz'if p=='GPL16221'else '.annot.gz')
 urls[f]=base+f'geo/platforms/{p[:-3]}nnn/{p}/'+('soft/'if p=='GPL16221'else 'annot/')+f
def get(k):
 url=urls[k]
 if (G/k).is_file():return
 for i in range(3):
  try:
   time.sleep(1.2+2*i)
   with urllib.request.urlopen(url,timeout=65)as r:
    d=r.read(180000000)
   if not d.startswith(b'\x1f\x8b'):raise ValueError(str(len(d)))
   gzip.decompress(d)
   (G/k).write_bytes(d);print('OK',k,len(d),flush=True);return
  except Exception as e:print(k,str(e)[:105],flush=True)
if __name__=='__main__':
 with concurrent.futures.ThreadPoolExecutor(3)as e:list(e.map(get,urls))
 print('missing',[k for k in urls if not(G/k).exists()])
