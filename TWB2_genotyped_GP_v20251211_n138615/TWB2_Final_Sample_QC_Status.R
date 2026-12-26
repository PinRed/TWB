library(dplyr)
# ============ TWB 2 ============
setwd("/SATA2TB/Taiwan_Biobank/TWB2_genotyped_GP_v20251211_n138615")

# Step 1: 以 .fam 第 2 欄 IID 對應 LabID，保留前導零
sample <- read.table(
  "TWB2.hg38.GP.20251211.fam",
  header = FALSE,
  colClasses = "character"
)
sample_id <- sample$V2
stopifnot(!anyNA(sample_id), !anyDuplicated(sample_id))

# 一欄為 IID，兩欄為 FID、IID
read_ids <- function(file, header = FALSE) {
  if (!file.exists(file)) stop("File not found: ", file)
  if (file.size(file) == 0) return(character())
  x <- read.table(file, header = header, colClasses = "character", comment.char = "")
  if (ncol(x) > 2) stop("Check ID columns: ", file)
  x[[ncol(x)]]
}

# Step 2: 讀取一般 Sample QC 和晶片內的 PCAiR 分組
GCR <- read_ids("Primary_Sample_QC/GCR/TWB2_S01_GCR_exclude.txt")
SEX <- read_ids("Primary_Sample_QC/Sex/TWB2_S02_sex.problems.txt")
HET <- read_ids("Primary_Sample_QC/HET/TWB2_batch_remove_samples_het.txt")
EAS <- read_ids("Population_structure_analysis/TWB2_EAS.id")
not_EAS <- read_ids("Population_structure_analysis/TWB2_NOT_EAS.id")
related_pairs <- read.csv2("SNP_QC/TWB2.related_pairs.tsv", header = TRUE, sep = "\t")
# 讀取 PCAiR 親緣關係
related_pairs <- read.delim(
  "SNP_QC/TWB2.related_pairs.tsv",
  header = TRUE,
  sep = "\t",
  colClasses = "character"
)

# 保留 Training，找出與 Training 有親緣關係的 Validation samples
related_validation <- unique(c(
  related_pairs %>%
    filter(Relation_Class == "Training",
           Relative_Class == "Validation") %>%
    pull(Relative_LabID),
  
  related_pairs %>%
    filter(Relation_Class == "Validation",
           Relative_Class == "Training") %>%
    pull(Relation_LabID)
))

# Summary
cat("Validation related to Training:", length(related_validation), "\n")

# PCAiR 原始 Relation
pcair_related <- read_ids(
  "SNP_QC/TWB2.relatedsamples.tsv",
  header = TRUE
)

# Step 3: 一般 QC 未通過先排除，Relation 和 Unrelation 僅作標註

sample_status <- data.frame(
  LabID = sample_id,
  GCR = as.integer(sample_id %in% GCR),
  SEX = as.integer(sample_id %in% SEX),
  HET = as.integer(sample_id %in% HET),
  `Predict no EAS population` = as.integer(sample_id %in% not_EAS),
  `PCAiR Relation` = as.integer(sample_id %in% pcair_related),
  `Validation related to Training` = as.integer(sample_id %in% related_pairs),
  check.names = FALSE
)

sample_status <- sample_status %>%
  mutate(
    Final_Status = case_when(
      GCR == 1 | SEX == 1 | HET == 1 | `Predict no EAS population` == 1 ~ "Exclude",
      !LabID %in% EAS ~ "Exclude",
      `PCAiR Relation` == 1 | `Validation related to Training` == 1 ~ "Relation",
      TRUE ~ "Unrelation"
    )
  )

# Step 4: 匯出 TWB2 Sample QC 結果
print(table(sample_status$Final_Status))
write.csv(sample_status, "../lab_info/TWB2_sample_QC_status.csv", row.names = FALSE)
