#!/usr/bin/env bash

set -euo pipefail
umask 000
# TWB1 hg19 轉 hg38
# Tools: UCSC liftOver, PLINK 1.9

########################################
# Settings
########################################

ARRAY="TWB1"
File="SNP_QC_FILE"
INPUT="${File}/${ARRAY}_F_SNPQC05_clean"
OUTPUT="${ARRAY}_GRCh38_SNPQC05_clean"
OUTDIR="${File}/Liftover_GRCh38"

CHAIN="${CHAIN:-../../hg19ToHg38.over.chain.gz}"
LIFTOVER="${LIFTOVER:-liftOver}"
PLINK="plink"

########################################
# Check files
########################################

echo "========================================"
echo "TWB1 PLINK hg19 -> hg38 Liftover"
echo "========================================"

for ext in bed bim fam; do
    if [[ ! -s "${INPUT}.${ext}" ]]; then
        echo "ERROR: Missing 4-4 input: ${INPUT}.${ext}" >&2
        exit 1
    fi
done

if [[ ! -s "${CHAIN}" ]]; then
    echo "ERROR: hg19ToHg38 chain not found: ${CHAIN}" >&2
    exit 1
fi

for tool in "${LIFTOVER}" "${PLINK}"; do
    if ! command -v "${tool}" >/dev/null 2>&1; then
        echo "ERROR: Command not found: ${tool}" >&2
        exit 1
    fi
done

if [[ -e "${OUTDIR}" ]]; then
    echo "ERROR: Output directory already exists: ${OUTDIR}" >&2
    exit 1
fi

########################################
# Temporary files
########################################

# 先寫入暫存目錄，通過 Step 7 後才移到 4-6 的輸入路徑。
TMP=$(mktemp -d "${File}/.liftover.XXXXXX")
trap 'if [[ -d "${TMP}" ]]; then echo "Incomplete run: ${TMP}" >&2; fi' EXIT

BIM="${INPUT}.bim"
INPUT_BED="${TMP}/source.bed"
OUTPUT_BED="${TMP}/mapped.bed"
UNMAPPED_BED="${TMP}/unmapped.bed"

MAPPED_VARIANTS="${TMP}/variants.tsv"
KEEP_SNPS="${TMP}/keep.ids"
UNMAPPED_SNPS="${TMP}/unmapped.ids"
UPDATE_MAP="${TMP}/update_bp.tsv"
FLIP_SNPS="${TMP}/negative_strand.ids"

########################################
# Step 1
# Check duplicate SNP IDs
########################################

echo ""
echo "[1/7] Checking SNP IDs..."

awk 'seen[$2]++ {
    print "ERROR: Duplicate SNP ID: " $2 > "/dev/stderr"
    exit 1
}' "${BIM}"

echo "No duplicate SNP IDs found."

########################################
# Step 2
# Convert BIM -> BED
########################################

echo ""
echo "[2/7] Converting BIM to BED..."

# 只轉換常染色體的雙等位 SNP。BIM 的 BP 從 1 起算，BED 的 start 從 0 起算。
awk -v excluded="${TMP}/excluded_source.ids" '
    BEGIN {OFS="\t"}
    $1 !~ /^([1-9]|1[0-9]|2[0-2])$/ || $4 < 1 ||
    $5 !~ /^[ACGT]$/ || $6 !~ /^[ACGT]$/ || $5 == $6 {
        print $2 > excluded
        next
    }
    {
        chr = "chr" $1
        start = $4 - 1
        end = $4
        # BED6 第六欄設為正股，liftOver 後可用這欄辨識負股映射。
        print chr, start, end, $2, 0, "+"
    }
' "${BIM}" > "${INPUT_BED}"

########################################
# Step 3
# Run LiftOver
########################################

echo ""
echo "[3/7] Running hg19 -> hg38 LiftOver..."

"${LIFTOVER}" \
    "${INPUT_BED}" \
    "${CHAIN}" \
    "${OUTPUT_BED}" \
    "${UNMAPPED_BED}"

########################################
# Step 4
# Create mapped / unmapped SNP lists
########################################

echo ""
echo "[4/7] Creating SNP lists..."

awk '!/^#/ && NF >= 4 {print $4}' "${UNMAPPED_BED}" > "${UNMAPPED_SNPS}"

# 僅保留映射到同條染色體、長度為 1 bp、且 ID 與目的座標皆唯一的紀錄。
awk -v excluded="${TMP}/excluded_mapping.ids" '
    BEGIN {OFS="\t"}
    pass == "source" {
        source_chr[$4] = $1
        next
    }
    pass == "count" {
        id_count[$4]++
        pos_count[$1, $3]++
        next
    }
    {
        if (source_chr[$4] == $1 && $3 == $2 + 1 && $6 ~ /^[+-]$/ &&
            id_count[$4] == 1 && pos_count[$1, $3] == 1) {
            print $4, $3, $6
        } else {
            print $4 > excluded
        }
    }
' pass=source "${INPUT_BED}" pass=count "${OUTPUT_BED}" pass=filter "${OUTPUT_BED}" > "${MAPPED_VARIANTS}"

cut -f1 "${MAPPED_VARIANTS}" > "${KEEP_SNPS}"

TOTAL=$(wc -l < "${BIM}")
MAPPED=$(wc -l < "${KEEP_SNPS}")
echo "Input SNPs:        ${TOTAL}"
echo "Unmapped by chain: $(wc -l < "${UNMAPPED_SNPS}")"
echo "Retained SNPs:     ${MAPPED}"

if [[ "${MAPPED}" -eq 0 ]]; then
    echo "ERROR: No uniquely mapped SNPs to retain." >&2
    exit 1
fi

########################################
# Step 5
# Create PLINK update-map and flip lists
########################################

echo ""
echo "[5/7] Creating hg38 position file and strand flip list..."

# variants.tsv 為 SNP_ID、hg38 BP、映射方向。PLINK --update-map 只讀前兩欄。
cut -f1,2 "${MAPPED_VARIANTS}" > "${UPDATE_MAP}"
awk '$3 == "-" {print $1}' "${MAPPED_VARIANTS}" > "${FLIP_SNPS}"

echo "Negative-strand SNPs: $(wc -l < "${FLIP_SNPS}")"

########################################
# Step 6
# Generate new PLINK dataset
########################################

echo ""
echo "[6/7] Creating new PLINK dataset..."

# 負股映射需要互補 A1/A2。沿用 4-4 的 SNP ID，供 4-6 核對；
# 4-7 確定 GRCh38 REF/ALT 後才產生新的 SNP ID。
FLIP_ARGS=()
if [[ -s "${FLIP_SNPS}" ]]; then
    FLIP_ARGS=(--flip "${FLIP_SNPS}")
fi

"${PLINK}" \
    --bfile "${INPUT}" \
    --extract "${KEEP_SNPS}" \
    --update-map "${UPDATE_MAP}" \
    "${FLIP_ARGS[@]}" \
    --keep-allele-order \
    --allow-no-sex \
    --make-bed \
    --out "${TMP}/${OUTPUT}"

########################################
# Step 7
# Final check
########################################

echo ""
echo "[7/7] Checking output..."

for ext in bed bim fam; do
    if [[ ! -s "${TMP}/${OUTPUT}.${ext}" ]]; then
        echo "ERROR: ${OUTPUT}.${ext} was not created." >&2
        exit 1
    fi
done

if [[ $(wc -l < "${TMP}/${OUTPUT}.bim") -ne "${MAPPED}" ]]; then
    echo "ERROR: Output SNP count does not match the retained SNP list." >&2
    exit 1
fi

# 確認轉換前後的 FID、IID 與樣本順序一致。
if ! cmp <(awk '{print $1, $2}' "${INPUT}.fam") \
         <(awk '{print $1, $2}' "${TMP}/${OUTPUT}.fam"); then
    echo "ERROR: Sample IDs or sample order changed." >&2
    exit 1
fi

mv -T "${TMP}" "${OUTDIR}"

echo ""
echo "========================================"
echo "DONE"
echo "========================================"
echo "Output files:"
echo "  ${OUTDIR}/${OUTPUT}.bed"
echo "  ${OUTDIR}/${OUTPUT}.bim"
echo "  ${OUTDIR}/${OUTPUT}.fam"
echo "SNP count: ${MAPPED}"
echo "First 5 variants:"
head -n 5 "${OUTDIR}/${OUTPUT}.bim"
