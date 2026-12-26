# Settings
library(data.table)
setwd("/SATA2TB/Taiwan_Biobank/TWB2_genotyped_GP_v20251211_n138615/SNP_QC")

samples <- "../../lab_info/TWB_sample_QC_status.csv"
if (!file.exists(samples)) samples <- "../../lab_info/TWB_sample_revised_PostQC.csv"
relation <- "TWB2.relatedsamples.tsv"
king <- "PCAiR_FILE/TWB2_relatedness_deg2plus.kin0"
out <- "TWB2.related_pairs.tsv"
kinship <- 0.0884

# Step 1: 依 TWB2 的 LabID 對應 Training、Validation，保留前導零
x <- fread(samples, select = c("Array", "LabID", "Cohort"), colClasses = "character")
x <- x[x$Array %in% "TWB2", ]

# Step 2: 4-8 決定哪些人是 Relation，4-7 查出每個人有哪些親屬
related <- readLines(relation, warn = FALSE)[-1]

p <- fread(king, header = TRUE, colClasses = "character")
setnames(p, "#IID1", "IID1", skip_absent = TRUE)
p[, KINSHIP := as.numeric(KINSHIP)]
p <- p[KINSHIP > kinship]
if (any(!p$IID1 %in% related & !p$IID2 %in% related))
  warning("有配對的雙方都不在 Relation 名單，請核對 4-7 和 4-8 是否為同一次分析。")

# Step 3: Relation 固定放左邊。雙方都是 Relation 時，各自列出對方
pairs <- rbind(
  p[IID1 %in% related, .(Relation_LabID = IID1, Relative_LabID = IID2, Kinship = KINSHIP)],
  p[IID2 %in% related, .(Relation_LabID = IID2, Relative_LabID = IID1, Kinship = KINSHIP)]
)
pairs <- unique(pairs)
if (!setequal(related, pairs$Relation_LabID) || anyDuplicated(pairs, by = c("Relation_LabID", "Relative_LabID")))
  stop("Check 4-7 KING and 4-8 PCAiR sample IDs and kinship.")

# Step 4: 標註雙方組別，查不到分組時保留配對並填 NA，不移除樣本
pairs[, Relation_Class := x$Cohort[match(Relation_LabID, x$LabID)]]
pairs[, Relative_Class := x$Cohort[match(Relative_LabID, x$LabID)]]
setcolorder(pairs, c("Relation_LabID", "Relation_Class", "Relative_LabID", "Relative_Class", "Kinship"))
setorder(pairs, Relation_LabID, -Kinship, Relative_LabID)
fwrite(pairs, out, sep = "\t", quote = FALSE, na = "NA")

cat("Class file:", samples, "\nRelation samples:", length(related), "\n")
print(pairs[, .(Rows = .N), by = .(Relation_Class, Relative_Class)])
