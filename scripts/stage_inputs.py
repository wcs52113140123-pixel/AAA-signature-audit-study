"""Stage available published inputs without overwriting a local analysis.
Optional argument is the extracted AAA data archive.
"""
from pathlib import Path
import shutil,sys,hashlib
def stage(a,b):
 if b.exists():
  print("Existing file retained",b)
  return
 b.parent.mkdir(parents=True,exist_ok=True)
 shutil.copyfile(a,b)
 print(a.name,"->",b)
for a in Path("results").glob("*.csv"):
 if a.name.startswith(("finngen","S1","S10","S12","S13","recomputed","colocalisation","benchmark")):continue
 stage(a,Path("processed/audit")/a.name)
for f in Path("results/coloc").glob("*.tsv"):
 stage(f,Path("processed/genetics/coloc")/f.name)
for group,folder in [("harmonised","isp_stats"),("unharmonised","isp_stats_unharmonized")]:
 stage(Path("results/geneformer")/group/"smc_delete_goal_shift.csv",Path("processed/scfm")/folder/"smc_delete_goal_shift.csv")
for src in Path("results/replay").rglob("*.csv"):
 stage(src,Path("processed")/src.relative_to("results/replay"))
if len(sys.argv)>1:
 hashes={s[66:]:s[:64] for s in Path("environment/archive_inputs.sha256").read_text().splitlines()}
 root=Path(sys.argv[1])
 for name,destination in {"gene_genetic_support.csv":"genetics/gene_genetic_support.csv","geneformer_deletion_goal_shift.csv":"scfm/isp_stats/smc_delete_goal_shift.csv","loco_cohorts_prepared.rds":"audit/phase2/cohorts_primary_publication.rds","matched_null_auc_B1000.rds":"audit/phase2/null_matrices_B1000.rds"}.items():
  src,=list(root.rglob(name))
  if hashlib.sha256(src.read_bytes()).hexdigest()!=hashes[name]: raise ValueError("Archive checksum mismatch: "+name)
  stage(src,Path("processed")/destination)
