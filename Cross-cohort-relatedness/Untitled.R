# Settings
library(data.table)
script <- grep("^--file=", commandArgs(), value = TRUE)
if (length(script)) setwd(dirname(normalizePath(sub("^--file=", "", script[1]))))
out <- "Output"
qc <- "../TWB2_genotyped_GP_v20251211_n138615/SNP_QC"
king <- file.path(qc, "PCAiR_FILE/TWB2_relatedness_deg2plus.kin0")

# Step 1: 比對 TWB2 原始 PCAiR 分組。只印統計，不列出 LabID，也不改動名單
x <- fread(file.path(out, "samples.tsv"), colClasses = "character")[Array == "TWB2"]
final <- fread(file.path(out, "TWB_sample_crossQC.csv"), colClasses = "character")
p <- fread(file.path(out, "pairs.tsv"), colClasses = "character")
stopifnot(!anyDuplicated(x$LabID), setequal(x$Cohort, c("Training", "Validation")))

# 4-8 輸出的兩個清單都有表頭。查不到 ID 時標為 Unknown
read_set <- function(name) {
  path <- file.path(qc, paste0("TWB2.", name, "samples.tsv"))
  if (!file.exists(path)) {
    message("Missing: ", path)
    return(character())
  }
  fread(path, header = TRUE, select = 1, colClasses = "character")[[1]]
}
rel <- read_set("related")
unrel <- read_set("unrelated")
stopifnot(!length(intersect(rel, unrel)))
x[, PCAiR := fcase(LabID %in% rel, "Related", LabID %in% unrel, "Unrelated", default = "Unknown")]
x[, Kept := LabID %in% final$LabID]
print(x[, .(Before = .N, Removed = sum(!Kept), After = sum(Kept)), by = .(Cohort, PCAiR)])

# Step 2: 固定左邊為 Training、右邊為 Validation，同一人可出現在多個配對
tv <- p[(Cohort1 == "Training" & Cohort2 == "Validation") |
          (Cohort1 == "Validation" & Cohort2 == "Training"),
        .(Train = fifelse(Cohort1 == "Training", IID1, IID2),
          Valid = fifelse(Cohort1 == "Validation", IID1, IID2), KINSHIP = as.numeric(KINSHIP))]
stopifnot(all(tv$Train %in% x[Cohort == "Training", LabID]),
          all(tv$Valid %in% x[Cohort == "Validation", LabID]), !anyDuplicated(tv, by = c("Train", "Valid")))
tv[, Train_PCAiR := x$PCAiR[match(Train, x$LabID)]]
tv[, Valid_PCAiR := x$PCAiR[match(Valid, x$LabID)]]
tv[, Both_in_final := Train %in% final$LabID & Valid %in% final$LabID]
cat("\nTraining x Validation\n")
print(tv[, .(Pairs = .N, Training_people = uniqueN(Train), Validation_people = uniqueN(Valid),
             Validation_removed = uniqueN(Valid[!Valid %in% final$LabID]), After = sum(Both_in_final))])
if (nrow(tv)) {
  print(tv[, .(Pairs = .N, Min_kinship = min(KINSHIP), Median_kinship = median(KINSHIP),
               Max_kinship = max(KINSHIP)), by = .(Train_PCAiR, Valid_PCAiR)])
}

# Step 3: 查看兩張晶片共同 SNP 估出的各組內配對，另列較高的 kinship
within_group <- p[Cohort1 == Cohort2, .(Cohort = Cohort1, KINSHIP = as.numeric(KINSHIP))]
if (nrow(within_group)) {
  print(within_group[, .(Pairs = .N, Median_kinship = median(KINSHIP), Max_kinship = max(KINSHIP),
                         Kin_ge_0.177 = sum(KINSHIP >= 0.177), Duplicate_or_MZ = sum(KINSHIP >= 0.354)),
                     by = Cohort])
}

# Step 4: 若仍有 4-7 的 KING 表，直接核對哪些配對上次也達門檻，不受 IID 順序影響
if (file.exists(king) && nrow(tv)) {
  old <- fread(king, colClasses = "character")
  setnames(old, "#IID1", "IID1", skip_absent = TRUE)
  ids <- x$LabID
  old <- old[IID1 %in% ids & IID2 %in% ids]
  if (nrow(old)) {
    tv[, In_4_7 := FALSE]
    tv[old, on = .(Train = IID1, Valid = IID2), In_4_7 := TRUE]
    tv[old, on = .(Train = IID2, Valid = IID1), In_4_7 := TRUE]
    print(tv[, .(Pairs = .N, Median_kinship = median(KINSHIP)), by = In_4_7])
  } else message("4-7 沒有可比對的 TWB2 配對，請核對 ID 和檔案版本。")
} else if (nrow(tv)) message("未找到 4-7 的 .kin0，略過舊 KING 配對比對。")
