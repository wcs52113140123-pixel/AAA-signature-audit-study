"""Verify Figure 4 independently of plotting and of the single-cell objects.
Optional argument: directory containing the four original AAA archive inputs.
Optional --ids: repeat script 27's mapping on the original ID files.
"""
import argparse,csv,math,hashlib
from pathlib import Path
from collections import Counter
if not __debug__: raise RuntimeError("Remove -O to enable the checks")
parser=argparse.ArgumentParser()
parser.add_argument("archive",nargs="?",type=Path)
parser.add_argument("--ids",action="store_true")
arg=parser.parse_args()
def read(path):
    with open(path,encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t" if str(path).endswith(".tsv") else ","))
def flag(v):
    assert v in ("True","False")
    return v=="True"
fig=Path("results/figure_source_data/Figure4")
d=read(fig/"fig4a_replication_donut.csv")
bon=read("results/finngen_bonferroni.csv")
assert len(bon)==len(set(r["entrez"] for r in bon))==261
for r in bon:
    assert float(r["magma_p_aaagen"])<.05/18329
    nom=float(r["magma_p_finngen"])<.05
    assert flag(r["nominal_p_lt_005"])==nom
    assert (nom and flag(r["top_snp_dir_concordant"]))==flag(r["replication_flag"])==(r["support_tier"] in ("strict","intermediate"))
assert {r["symbol"] for r in bon if flag(r["nominal_p_lt_005"]) and not flag(r["replication_flag"])}=={"APOB","VEGFA"}
assert [sum(flag(r[k]) for r in bon) for k in ("nominal_p_lt_005","replication_flag","pqtl_study_available","coloc_pqtl_tested")]==[174,172,78,70]
assert Counter(r["support_tier"] for r in bon)==dict(strict=11,intermediate=161,loose=20,none=69)
for r,(h,n) in zip(d,[(174,261),(448,5509)],strict=True):
    assert int(r["n"])==n and int(r["n_nominal_finngen_p05"])==h and math.isclose(float(r["fraction"]),h/n)
print("FinnGen 174 nominal, 172 directionally concordant, 11 strict and 161 intermediate")
mapped=read("results/colocalisation_mapped.csv")
raw={}; arterial=[]; post=[]
for name,n,h,m in [("aorta",3608,29,18),("tibial",3477,20,15),("pqtl",72,5,5)]:
    tag="eqtl_"+name if name!="pqtl" else name
    raw[name]=a=read("results/coloc/coloc_results_"+tag+".tsv")
    assert len(a)==len({r["gene_id"] for r in a})==n
    hits={r["gene_id"] for r in a if float(r["PP.H4"])>.8}
    kept={r["entrez"] for r in mapped if r["source"]==name and float(r["PP.H4"])>.8}
    assert len(hits)==h and len(kept)==m
    if name!="pqtl": arterial.append(hits);post.append(kept)
assert len(mapped)==38
for (u,v),i,j in [(arterial,9,40),(post,6,27)]:
    assert len(u&v)==i and len(u|v)==j
print("Arterial intersection/union: pre-mapping 9/40, mapped 6/27")
if arg.archive:
    for line in Path("environment/archive_inputs.sha256").read_text().splitlines():
        h,name=line.split()
        p,=arg.archive.rglob(name)
        assert hashlib.sha256(p.read_bytes()).hexdigest()==h,name
        if name=="gene_genetic_support.csv": g=read(p)
    assert len(g)==18329
    byid={r["entrez"]:r for r in g if float(r["magma_p_aaagen"])<.05/len(g)}
    assert len(byid)==261
    for r in bon:
        original=byid[r["entrez"]]
        for k,v in r.items():
            src=original["rep_magma_nominal" if k=="nominal_p_lt_005" else k]
            assert (float(v)==float(src) if k.startswith("magma_p_") else v==src),(r["symbol"],k)
    lo=[float(r["magma_p_finngen"]) for r in g if float(r["magma_p_aaagen"])>.5 and r["magma_p_finngen"]]
    assert (len(lo),sum(v<.05 for v in lo))==(5509,448)
    for tag,n in zip(raw,[2517,2493,72]):
        key="coloc_"+tag+"_PP.H4"
        completed={r["entrez"]:float(r[key]) for r in g if r[key]}
        assert len(completed)==n
        for r in mapped:
            if r["source"]==tag:assert math.isclose(completed[r["entrez"]],float(r["PP.H4"]),abs_tol=1e-12,rel_tol=0)
    print("Verified four archive digests, all 261 records, the comparison ring and mapped results")
if arg.ids:
    folder=Path("processed/genetics")
    ids=read(folder/"work/ensg_entrez_map.tsv")
    genes=read(folder/"magma/magma_gene_results_merged.csv")
    mapping={r["ensg"]:r["entrez"] for r in ids if r["entrez"] not in ("","NA")}
    symbols={r["symbol"]:r["entrez"] for r in genes}
    universe={r["entrez"] for r in genes}
    for name,n in zip(raw,[2517,2493,72]):
        best={}
        for r in raw[name]:
            key=(symbols if name=="pqtl" else mapping).get(r["gene_id"])
            if key in universe:best[key]=max(best.get(key,0.),float(r["PP.H4"]))
        target={r["entrez"]:float(r["PP.H4"]) for r in mapped if r["source"]==name}
        assert len(best)==n and {k for k,p in best.items() if p>.8}==target.keys()
        assert all(math.isclose(best[k],v,abs_tol=1e-12,rel_tol=0) for k,v in target.items())
    print("ID remapping verified")
else:print("ID remapping not run. Supply the inputs described in README and use --ids.")
