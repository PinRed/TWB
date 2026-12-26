ARRAY=TWB2
EAS=../Population_structure_analysis/${ARRAY}_EAS.id
relation=${ARRAY}.relatedsamples.tsv

awk 'NR==FNR {a[$1]=1; next} !($1 in a) {print $1, $1}' "$relation" "$EAS" > ${ARRAY}_unrelated_keep.id

rm -rf PCAiR_FILE