#!/bin/bash
# MAGMA v1.10 gene analysis, SNP-wise mean model, window 35kb up / 10kb down, 1000G phase3 EUR (n=503, locally built) LD reference.
set -euo pipefail
ROOT=$(cd -- "$(dirname -- "$0")/.." && pwd -P)
G="$ROOT/processed/genetics"; W="$G/work"; M="$ROOT/raw/magma"; MG="$M/bin/magma"
REF="$ROOT/raw/kg1000/eur/g1000_eur"; NB=48
mkdir -p "$G/magma"
cd "$G/magma"
"$MG" --annotate window=35,10 --snp-loc "$W/aaagen.snploc" --gene-loc "$M/NCBI37.3.gene.loc" --out aaagen_35up10down > /dev/null
"$MG" --annotate window=35,10 --snp-loc "$W/finngen.snploc" --gene-loc "$M/NCBI38.gene.loc" --out finngen_35up10down > /dev/null
run(){ tag=$1; pv=$2; nspec=$3
  local pids=()
  for b in $(seq 1 $NB); do "$MG" --batch $b $NB --bfile "$REF" --pval "$pv" "$nspec" --gene-annot ${tag}_35up10down.genes.annot --gene-model snp-wise=mean --out ${tag}_genes > /dev/null 2>&1 & pids+=("$!"); done
  for pid in "${pids[@]}"; do wait "$pid"; done
  "$MG" --merge ${tag}_genes --out ${tag}_genes > /dev/null
  echo "$tag: $(($(wc -l < ${tag}_genes.genes.out)-1)) genes"; }
run aaagen "$W/aaagen.pval" ncol=N
run finngen "$W/finngen.pval" N=465124
