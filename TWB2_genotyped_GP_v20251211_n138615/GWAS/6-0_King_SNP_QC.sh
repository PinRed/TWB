#!/usr/bin/env bash
# ==============================================================================
# Pipeline Step: TWB2 GWAS PCAiR
# Output: GWAS/Output/PCA/TWB2_GWAS_PCA.eigenvec
# ==============================================================================


set -euo pipefail

# Settings
ARRAY=TWB2
BFILE="../SNP_QC/SNP_QC_FILE/${ARRAY}_F_SNPQC05_clean"
output="Output"
tmp="${output}/tmp"
threads=24
kinship=0.0884

mkdir -p "${output}"
mkdir -p "$tmp"

# Check files exists
if [[ -s "${BFILE}.bed" && -s "${BFILE}.bim" && -s "${BFILE}.fam" ]]; then
  echo "Input files exist."
else
  echo "Input files do not exist. Please check the path."
  exit 1
fi


# Step 1 : Prepare training sample for PCAiR
awk -F',' 'BEGIN {OFS="\t"}
NR > 1 {
    gsub(/["\r]/, "", $0)
    if ($3 == "Training" && $4 == "TWB2")
        print $5, $5
}' ../../lab_info/TWB_sample_revised_PostQC.csv > ${tmp}/candidates.keep

# Step 2: 只用訓練樣本做 SNP QC 和 LD pruning
plink2 \
  --bfile "$input" \
  --keep "$tmp/candidates.keep" \
  --autosome --snps-only just-acgt \
  --max-alleles 2 --rm-dup exclude-all \
  --maf 0.05 --geno 0.02 \
  --indep-pairwise 1000 1 0.1 \
  --threads "$threads" \
  --out "$tmp/LD"

# Step 3: 用 KING 找出訓練樣本中的近親
plink2 \
  --bfile "$input" \
  --keep "$tmp/candidates.keep" \
  --extract "$tmp/LD.prune.in" \
  --make-king-table cols=id,nsnp,kinship \
  --king-table-filter "$kinship" \
  --threads "$threads" \
  --out "$tmp/KING"
zstd -d ${tmp}/KING.kin0.zst \
     -o ${tmp}/KING.kin0

# Step 4: 用同一組 SNP 做 PCAiR，投影訓練組中的近親
plink2 \
  --bfile "$input" \
  --keep "$tmp/project.keep" \
  --extract "$tmp/candidates.keep" \
  --make-bed \
  --threads "$threads" \
  --out "$tmp/LD_pruned"