#!/bin/bash
set -Eeuo pipefail

# ==========================================
# TWB2 Minimac4 Imputation QC
# GRCh38 / 1000G EAS
# ==========================================

ARRAY="TWB2"

INPUT_DIR="Phased_Impute_VCF/Imputed"

OUT_DIR="Phased_Impute_VCF"
LOG_DIR="${OUT_DIR}/logs"

FAILED_FILE="${LOG_DIR}/failed_QC_chr.txt"
OOM_FILE="${LOG_DIR}/oom_QC_chr.txt"
SUCCESS_FILE="${LOG_DIR}/success_QC_chr.txt"

: > "$FAILED_FILE"
: > "$OOM_FILE"
: > "$SUCCESS_FILE"

# ==========================================
# Helper functions
# ==========================================

check_oom() {
    local logfile="$1"
    local step="$2"

    if [[ -f "$logfile" ]] &&
       grep -Eqi \
       "out of memory|bad_alloc|cannot allocate memory|oom-kill|killed process" \
       "$logfile"; then
        echo "${CHR}:${step}" >> "$OOM_FILE"
    fi
}

fail_step() {
    local step="$1"
    local logfile="${2:-}"

    echo "chr${CHR}: ${step} FAILED"
    echo "$CHR" >> "$FAILED_FILE"

    if [[ -n "$logfile" ]]; then
        check_oom "$logfile" "$step"
    fi

    exit 1
}

# ==========================================
# File paths
# ==========================================

for CHR in {1..22}; do
    IMPUTE_OUT="${INPUT_DIR}/${ARRAY}_chr${CHR}_imputed"
    IMPUTE_VCF="${IMPUTE_OUT}.dose.vcf.gz"

    # ==========================================
    # Step 5: Final QC
    # INFO/R2 > 0.7
    # MAF > 0.005
    # ==========================================

    echo "=================================="
    echo "chr${CHR}: FINAL IMPUTATION QC"
    echo "Start: $(date)"
    echo "=================================="

    QC_OUT="${OUT_DIR}/${ARRAY}_chr${CHR}_imputed_QC.vcf.gz"
    QC_LOG="${LOG_DIR}/chr${CHR}.final_qc.log"
    QC_SUMMARY="${LOG_DIR}/chr${CHR}.final_qc.summary.txt"

    VCF_HEADER=$(bcftools view -h "$IMPUTE_VCF") ||
        fail_step "read_imputed_header"

    if ! grep -q '^##INFO=<ID=R2,' <<< "$VCF_HEADER"; then
        fail_step "missing_R2_tag"
    fi

    if ! grep -q '^##INFO=<ID=AF,' <<< "$VCF_HEADER"; then
        fail_step "missing_AF_tag"
    fi

    # Count variants before QC
    N_BEFORE=$(bcftools index -n "$IMPUTE_VCF" 2>/dev/null ||
        bcftools view -H "$IMPUTE_VCF" | wc -l)

    echo "Variants before QC: $N_BEFORE"

    # Filter by imputation quality and MAF
    # MAF = min(AF, 1-AF)
    if ! bcftools view \
        -i 'INFO/R2>0.7 && INFO/AF>0.005 && INFO/AF<0.995' \
        -Oz \
        -o "$QC_OUT" \
        "$IMPUTE_VCF" \
        > "$QC_LOG" 2>&1; then

        fail_step "final_qc" "$QC_LOG"
    fi

    # Validate output
    if [[ ! -s "$QC_OUT" ]] ||
    ! bcftools view -h "$QC_OUT" >/dev/null 2>&1; then
        fail_step "final_qc_output" "$QC_LOG"
    fi

    # Index QC VCF
    if ! bcftools index -f -t "$QC_OUT"; then
        fail_step "final_qc_index" "$QC_LOG"
    fi

    # Count variants after QC
    N_AFTER=$(bcftools index -n "$QC_OUT")

    # Calculate retention rate
    RETENTION=$(awk -v a="$N_AFTER" -v b="$N_BEFORE" \
        'BEGIN {if(b>0) printf "%.2f",100*a/b; else print "NA"}')

    # Write QC summary
    {
        echo "=================================="
        echo "TWB2 Imputation Final QC"
        echo "=================================="
        echo "Chromosome: chr${CHR}"
        echo "INFO/R2 threshold: > 0.7"
        echo "MAF threshold: > 0.005"
        echo "Variants before QC: $N_BEFORE"
        echo "Variants after QC: $N_AFTER"
        echo "Retention rate: ${RETENTION}%"
        echo "Output: $QC_OUT"
        echo "Date: $(date)"
        echo "=================================="
    } | tee "$QC_SUMMARY"

    echo "chr${CHR}: FINAL QC SUCCESS"
done

# ==========================================
# Step 5: Success
# ==========================================

echo "$CHR" >> "$SUCCESS_FILE"

echo
echo "=================================="
echo "FINAL SUMMARY"
echo "=================================="

echo "Chromosome: chr${CHR}"
echo "Status: SUCCESS"
echo "Imputed VCF: $IMPUTE_VCF"
echo "End: $(date)"
echo "=================================="

echo "All chr${CHR} steps completed successfully."
