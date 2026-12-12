# Combine Sex and HET QC results to remove samples failing either check
ARRAY=TWB1

sex="./Sex/${ARRAY}_S02_sex.problems.txt"
het="./HET/${ARRAY}_batch_remove_samples_het.txt"
exclude="${ARRAY}_QC_sex_het.txt"

awk 'NF {
    if (NF != 2) { print "Invalid FID/IID row: " FILENAME ":" FNR > "/dev/stderr"; exit 1 }
    print $1, $2
}' "$sex" "$het" | LC_ALL=C sort -u > "$exclude"

######################
# After GCR QC, do Sex check and het QC

plink2 \
--bfile GCR/"${ARRAY}"_S01_GCR \
--remove "${ARRAY}_QC_sex_het.txt" \
--make-bed \
--out "${ARRAY}_S03_QC"
