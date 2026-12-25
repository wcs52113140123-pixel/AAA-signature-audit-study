#!/bin/bash
# Build 1000 Genomes Phase 3 EUR (n=503) PLINK reference, GRCh37, biallelic SNVs, MAC>=1 in EUR.
# Substitute for MAGMA's g1000_eur (Zenodo 24716621 unreachable: HTTP 403 rate-limit).
set -euo pipefail
K=./raw/kg1000
if [ -z "${VCFDIR:-}" ]; then
  VCFDIR=$K
  if [ -f "$K/validated/ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz" ]; then VCFDIR=$K/validated; fi
fi
export VCFDIR
O=$K/eur; mkdir -p "$O"
awk '$3=="EUR"{print $1}' $K/integrated_call_samples_v3.20130502.ALL.panel > $O/eur_ids.txt
build(){ set -euo pipefail; c=$1
  plink2 --vcf $VCFDIR/ALL.chr$c.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz \
    --keep $O/eur_ids.txt --snps-only just-acgt --max-alleles 2 --mac 1 \
    --set-missing-var-ids @:#:\$r:\$a --new-id-max-allele-len 50 \
    --threads 4 --memory 8000 --make-bed --out $O/tmp_chr$c > /dev/null 2>&1
  # IDs: rsID when present, else chr:pos:ref:alt; remove duplicated IDs entirely
  cut -f2 $O/tmp_chr$c.bim | sort | uniq -d > $O/dup_chr$c.txt
  plink2 --bfile $O/tmp_chr$c --exclude $O/dup_chr$c.txt --threads 4 --memory 8000 --make-bed --out $O/g1000_eur_chr$c > /dev/null 2>&1
  rm -f $O/tmp_chr$c.*; echo "chr$c $(wc -l < $O/g1000_eur_chr$c.bim) variants, dupIDs removed $(wc -l < $O/dup_chr$c.txt)"
}
export -f build; export K O
seq 1 22 | xargs -P 22 -I{} bash -c 'build {}'
for c in $(seq 2 22); do echo $O/g1000_eur_chr$c; done > $O/mergelist.txt
plink --bfile $O/g1000_eur_chr1 --merge-list $O/mergelist.txt --make-bed --allow-no-sex --out $O/g1000_eur > $O/merge.log 2>&1 || { echo MERGE_FAIL; tail -5 $O/g1000_eur.log; exit 1; }
wc -l $O/g1000_eur.bim $O/g1000_eur.fam
