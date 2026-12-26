# Settings
setwd("/SATA2TB/Taiwan_Biobank/Cross-cohort-relatedness")
library(data.table)

qc <- "../TWB2_genotyped_GP_v20251211_n138615/SNP_QC"
samples <- "../lab_info/TWB_sample_revised_PostQC.csv"
out <- "Output"
kinship <- 0.0884
id <- commandArgs(trailingOnly = TRUE)
if (length(id) > 1L) stop("Usage: Rscript lookup_TWB2_kinship.R [LabID]")

# Step 1: 先用排除前的名單查組別，保留 LabID 前導零
x <- fread(samples, select = c("LabID", "Cohort"), colClasses = "character")
groups <- c("Training", "Validation", "Testing")
x[, Cohort := groups[match(tolower(trimws(Cohort)), tolower(groups))]]
stopifnot(!anyNA(x), !anyDuplicated(x$LabID), all(nzchar(x$LabID)))

# Related / Unrelated 直接查 4-8 的結果，不從配對次數推測
pcair <- character()
if (length(id)) {
  for (label in c("Related", "Unrelated")) {
    file <- file.path(qc, paste0("TWB2.", tolower(label), "samples.tsv"))
    if (!file.exists(file)) next
    ids <- fread(file, header = TRUE, select = 1, colClasses = "character")[[1]]
    stopifnot(!anyNA(ids), !any(ids %in% names(pcair)))
    pcair[ids] <- label
  }
}

# 尚未完成 Sample_QC.R 時，After 和 Both_in_final 顯示 NA
done <- file.exists(file.path(out, "QC.done"))
if (done) {
  files <- c(samples, file.path(out, c("TWB_sample_crossQC.csv", "excluded.tsv")))
  stopifnot(identical(readLines(file.path(out, "QC.done")), unname(tools::md5sum(files))))
  final <- fread(files[2], select = "LabID", colClasses = "character")$LabID
} else message("尚未完成 Cross-cohort Sample QC，僅查看排除前的配對。")

# Step 2: 分開查 TWB2 原始 PCAiR 和 Joint KING，避免混用兩份 SNP 結果
paths <- c(TWB2_4_7 = file.path(qc, "PCAiR_FILE/TWB2_relatedness_deg2plus.kin0"),
           Joint_KING = file.path(out, "KING.kin0"))
if (file.exists(file.path(out, "KING.done"))) {
  inputs <- c(samples, file.path(out, "samples.tsv"))
} else paths <- paths["TWB2_4_7"]

if (!file.exists(paths[1])) message("缺少 4-7 的 .kin0，無法確認 TWB2 原始配對。")
if (!any(file.exists(paths))) stop("No KING table available.")
for (source_name in names(paths)) {
  path <- paths[[source_name]]
  if (!file.exists(path)) next
  p <- fread(path, colClasses = "character")
  setnames(p, "#IID1", "IID1", skip_absent = TRUE)
  p[, KINSHIP := as.numeric(KINSHIP)]
  stopifnot(all(is.finite(p$KINSHIP)), !anyNA(p$IID1), !anyNA(p$IID2), all(p$IID1 != p$IID2))
  # GENESIS 用嚴格大於，Joint KING 依 Sample_QC.R 保留達門檻配對
  if (source_name == "TWB2_4_7") p <- p[KINSHIP > kinship] else stopifnot(all(p$KINSHIP >= kinship))
  p[, Cohort1 := x$Cohort[match(IID1, x$LabID)]]
  p[, Cohort2 := x$Cohort[match(IID2, x$LabID)]]
  if (source_name == "Joint_KING") stopifnot(!anyNA(p$Cohort1), !anyNA(p$Cohort2))
  p[, Both_in_final := if (done) IID1 %in% final & IID2 %in% final else NA]
  
  # Step 3: Training 和 Validation 都可能出現在第一欄或第二欄
  tv <- p[(Cohort1 == "Training" & Cohort2 == "Validation") |
            (Cohort1 == "Validation" & Cohort2 == "Training")]
  cat("\n", source_name, "  Training x Validation\n", sep = "")
  print(tv[, .(Before = .N, Validation_people = uniqueN(fifelse(Cohort1 == "Validation", IID1, IID2)),
               After = if (done) sum(Both_in_final) else NA_integer_)])
  
  # Step 4: 有指定 LabID 才顯示個別親屬。組別 NA 表示該人未列入 PostQC
  if (!length(id)) next
  hit <- p[IID1 == id | IID2 == id]
  hit[, Relative_ID := fifelse(IID1 == id, IID2, IID1)]
  hit[, Relative_Cohort := fifelse(IID1 == id, Cohort2, Cohort1)]
  hit[, TWB2_PCAiR := unname(pcair[Relative_ID])]
  hit[, Relative_in_final := if (done) Relative_ID %in% final else NA]
  cat("LabID =", id, " Cohort =", x$Cohort[match(id, x$LabID)],
      " TWB2_PCAiR =", pcair[id], " In_final =", if (done) id %in% final else NA, "\n")
  print(hit[order(-KINSHIP), .(Relative_ID, Relative_Cohort, TWB2_PCAiR, KINSHIP, Relative_in_final, Both_in_final)],
        nrows = Inf)
}
