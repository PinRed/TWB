#!/usr/bin/env bash
set -euo pipefail
umask 000

# Settings
TWB1="../TWB1_genotyped_GP_v20251211_n27652/SNP_QC/Harmonization/TWB1_F_SNPQC06_refassigned"
TWB2="../TWB2_genotyped_GP_v20251211_n138615/SNP_QC/Harmonization/TWB2_F_SNPQC06_refassigned"
high_ld="../1kGP_SGDP_prep/metadata/HIGH_LD_REGION_BED_all_builds/HIGH_LD_REGION_BED_hg38.txt"
samples="../lab_info/TWB_sample_revised_PostQC.csv"
out="Output"
threads=24
kinship=0.0884

# Remove King and QC files if exist
rm -f "$out/KING.done" "$out/QC.done"

# When the shell shotdown, remove the temporary directory
[[ -s ${high_ld} ]] || { echo "Check hg38 HIGH_LD_REGION_BED_hg38.txt" >&2; exit 1; }
tmp=$(mktemp -d "$out/.joint.XXXXXXX")
trap 'rm -rf "$tmp"' EXIT

# Step 1: Perform SNP QC separately
for chip in TWB1 TWB2; do
    plink2 \
        --pfile "${!chip}" \
        --keep "${out}/${chip}.keep" \
        --set-all-var-ids '@:#:$r:$a' \
        --extract "${out}/common.id" \
        --exclude bed0 "${high_ld}" \
        --autosome \
        --max-alleles 2 \
        --maf 0.05 \
        --threads "$threads" \
        --make-bed \
        --out "${tmp}/${chip}"
    cut -f2 "${tmp}/${chip}.bim" | sort > "${tmp}/${chip}.id"
    cp "${tmp}/${chip}.log" "${out}/"{chip}.log
done


# Step 2 : Merge the two cohorts
comm -12 "${tmp}/TWB1.id" "${tmp}/TWB2.id" > "${out}/common_qc.id"
[[ -s "$out/common_qc.id" ]] || { echo "No shared SNPs after QC" >&2; exit 1; }


plink \
    --bfile "${tmp}/TWB1" \
    --bmerge "${tmp}/TWB2" \
    --extract "${out}/common_qc.id" \
    --keep-allele-order \
    --make-bed \
    --out "${tmp}/joint"

cmp "$out/common_qc.id" <(awk '{print $2}' "$tmp/joint.bim" | sort)
cmp <(awk 'FNR>1 {print $1,$2}' "$out/TWB1.keep" "$out/TWB2.keep" | sort) \
    <(awk '{print $1,$2}' "$tmp/joint.fam" | sort)
cp "$tmp/joint.log" "$tmp/joint.fam" "$out/"

# Step 3: 兩張晶片一起做 LD pruning
plink2 \
  --bfile "$tmp/joint" \
  --indep-pairwise 5000kb 1 0.2 \
  --threads "$threads" \
  --out "$out/LD"

# Step 4: 計算所有組內及跨組配對，只輸出達門檻者
if (( $(wc -l < "$out/LD.prune.in") < 10000 )); then
    echo "Warning: < 10,000 SNPs for KING. Review allele matching and SNP QC." >&2
fi
plink2 \
  --bfile "$tmp/joint" \
  --extract "$out/LD.prune.in" \
  --make-king-table cols=id,nsnp,kinship \
  --king-table-filter "$kinship" \
  --threads "$threads" \
  --out "$out/KING"

echo "$kinship" > "$out/KING.done"