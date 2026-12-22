#!/usr/bin/env bash
mkdir -p SNP_QC_FILE
mkdir -p Harmonization

umask 000
ARRAY=TWB2
Input_BFILE="SNP_QC_temp/${ARRAY}_F_SNPQC04_hwe"
Exclude_SNPs="TWB2_F_SNPQC05_batch_effect/problematic_variants_to_exclude.txt"
OUTDIR="SNP_QC_FILE/"

plink2 \
  --bfile "${Input_BFILE}" \
  --exclude "${Exclude_SNPs}" \
  --make-bed \
  --out "${OUTDIR}${ARRAY}_F_SNPQC05_rmBatch"

plink2 \
  --bfile "${OUTDIR}${ARRAY}_F_SNPQC05_rmBatch" \
  --set-all-var-ids '@:#:$r:$a' \
  --make-bed \
  --out "${OUTDIR}${ARRAY}_F_SNPQC05_clean"


rm -rf SNP_QC_temp/ \
  "${ARRAY}_F_SNPQC05_batch_effect"/B{0001..0153} \
  "${OUTDIR}${ARRAY}_F_SNPQC05_rmBatch".{bed,bim,fam,log}