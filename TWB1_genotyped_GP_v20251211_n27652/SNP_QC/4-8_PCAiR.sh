#!/bin/bash
# ==============================================================================
# Pipeline Step: TWB1 Familial Relatedness Check
# Target Dataset: TWB1 cohort
# Inputs:
#   - TWB1_F_SNPQC05_clean.{bed,bim,fam} (TWB1 dataset after SNP QC)
# Outputs:
#   - TWB1_F_SNPQC05_qc.{bed,bim,fam} (TWB1 dataset after QC for relatedness check)
#   - TWB1_F_SNPQC05_prune.{bed,bim,fam} (TWB1 dataset after LD pruning)
#   - TWB1_F_SNPQC05_duplicate.kin0 (KING duplicate check results)
#   - TWB1_F_SNPQC05_relatedness_deg2plus.kin0 (KING relatedness check results for 2nd degree relatives)
# Workflow:
#   1. Perform QC on the dataset for relatedness check missingness > 0.01 and  MAF > 0.05
#   2. Perform LD pruning to reduce SNP redundancy 5000kb 1 0.2
#   3. Run King Table filter > 0.0884 to identify related samples (2nd degree relatives and above)
# ==============================================================================

# 從基本QC完的資料中， 取出近親樣本 > 0.0884 (2nd degree relatives)
# 後續利用R做PCAiR
###############################################################
# Step 1: QC
# Step 2: LD pruning
# Step 3: KING duplicate check
# Step 4: KING relatedness check
umask 000
mkdir -p PCAiR_FILE

ARRAY=TWB1
input="SNP_QC_FILE/Liftover_GRCh38/TWB1_GRCh38_SNPQC05_clean"
output="PCAiR_FILE"

plink2 \
  --bfile ${input} \
  --extract ../Batch-level_SNP_QC/intersect_snps_chrpos_refalt.id \
  --exclude bed0 /SATA2TB/Taiwan_Biobank/1kGP_SGDP_prep/metadata/HIGH_LD_REGION_BED_all_builds/HIGH_LD_REGION_BED_hg38.txt \
  --make-bed \
  --out ${output}/${ARRAY}_SNPQC05
  
# LD pruning
plink2 \
  --bfile ${output}/${ARRAY}_SNPQC05 \
  --geno 0.01 \
  --maf 0.05 \
  --make-bed \
  --out ${output}/${ARRAY}_SNPQC05_qc

plink2 \
  --bfile ${output}/${ARRAY}_SNPQC05_qc \
  --indep-pairwise 5000kb 1 0.2 \
  --out ${output}/${ARRAY}_SNPQC05_prune
  
 plink2 \
  --bfile ${output}/${ARRAY}_SNPQC05_qc \
  --extract ${output}/${ARRAY}_SNPQC05_prune.prune.in \
  --make-bed \
  --out ${output}/${ARRAY}_SNPQC05_ldpruned 

king -b ${output}/${ARRAY}_SNPQC05_ldpruned.bed \
     --duplicate \
     --prefix ${output}/${ARRAY}_SNPQC05_duplicate
     
# 用King Table filter
plink2 --bfile ${output}/${ARRAY}_SNPQC05_ldpruned \
  --make-king-table zs cols=id,nsnp,kinship \
  --king-table-filter 0.0884 \
  --out ${output}/${ARRAY}_hg38_relatedness_deg2plus

# 解壓縮
zstd -d ${output}/${ARRAY}_hg38_relatedness_deg2plus.kin0.zst \
     -o ${output}/${ARRAY}_hg38_relatedness_deg2plus.kin0