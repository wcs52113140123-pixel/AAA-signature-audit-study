from ipf_get import *
urls.clear()
for k in "GSE32537 GSE47460-GPL14550 GSE47460-GPL6480 GSE92592 GSE173355 GSE124685 GSE15197".split():
 g=k.split('-')[0];f=k+'_series_matrix.txt.gz';urls[f]=base+f'geo/series/{g[:-3]}nnn/{g}/matrix/{f}'
for f in 'GSE92592_gene.counts.txt.gz GSE124685_FPKM_Matrix_84_samples.txt.gz GSE173355_RiboDeplete_Counts.txt.gz'.split():
 g=f.split('_')[0];urls[f]=base+f'geo/series/{g[:-3]}nnn/{g}/suppl/{f}'
for p in ('GPL6480',):
 f=p+('_family.soft.gz'if p=='GPL14550'else '.annot.gz')
 urls[f]=base+f'geo/platforms/{p[:-3]}nnn/{p}/'+('soft/'if p=='GPL14550'else 'annot/')+f
with concurrent.futures.ThreadPoolExecutor(3)as e:list(e.map(get,urls))
print('missing',[k for k in urls if not(G/k).exists()])
