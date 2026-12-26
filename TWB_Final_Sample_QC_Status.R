# Settings
library(dplyr)
setwd("/SATA2TB/Taiwan_Biobank/lab_info")

# Step 1: 讀取原始分組，Release_No 和 LabID 保留前導零
TWB_status <- read.csv("TWB_sample_revised_PreQC.csv", colClasses = "character")

# 舊版 write.csv 將 LabID 寫在列名，讀入後欄名為 X
read_status <- function(file, array) {
  x <- read.csv(file, colClasses = "character")
  if (!"LabID" %in% names(x)) x$LabID <- x$X
  stopifnot(all(c("LabID", "Final_Status") %in% names(x)),
            !anyNA(x$LabID), !anyDuplicated(x$LabID))
  data.frame(Array = array, LabID = x$LabID, Status = x$Final_Status)
}

TWB1_Sample <- read_status("TWB1_sample_QC_status.csv", "TWB1")
TWB2_Sample <- read_status("TWB2_sample_QC_status.csv", "TWB2")

# Step 2: 依 Array 和 LabID 核對 QC，重新判定三組的保留名單
groups <- c("Training", "Testing", "Validation")
TWB_status <- TWB_status %>%
  select(Release_No, Cohort, Array, LabID) %>%
  mutate(
    Array = toupper(trimws(Array)),
    Array = if_else(Array %in% c("1", "2"), paste0("TWB", Array), Array),
    Cohort = groups[match(tolower(trimws(Cohort)), tolower(groups))]
  ) %>%
  left_join(bind_rows(TWB1_Sample, TWB2_Sample), by = c("Array", "LabID")) %>%
  mutate(
    Status = coalesce(Status, "Not found"),
    # 三組均保留通過一般 QC 的樣本，跨組親緣由 Sample_QC.R 處理
    Revised_Keep_2 = Cohort %in% groups & Status %in% c("Relation", "Unrelation")
  )

# Step 3: 沿用原始分組，不依整張晶片的 PCAiR 結果移除親屬
TWB_status_post <- TWB_status %>%
  filter(Revised_Keep_2) %>%
  select(Release_No, Cohort, Array, LabID)

print(table(TWB_status$Cohort, TWB_status$Status, useNA = "ifany"))
print(table(TWB_status_post$Cohort))
stopifnot(!anyNA(TWB_status_post), setequal(TWB_status_post$Cohort, groups),
          !anyDuplicated(TWB_status_post$LabID), !anyDuplicated(TWB_status_post$Release_No),
          all(TWB_status_post$Array == ifelse(TWB_status_post$Cohort == "Testing", "TWB1", "TWB2")))

# Step 4: 另存 QC 狀態與四欄 PostQC 名單，保留原始 PreQC 檔案
write.csv(TWB_status, "TWB_sample_QC_status.csv", row.names = FALSE)
write.csv(TWB_status_post, "TWB_sample_revised_PostQC.csv", row.names = FALSE)
