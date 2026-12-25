# Settings
setwd("/SATA2TB/Taiwan_Biobank/Cross-cohort-relatedness")
library(data.table)

twb <- c(TWB1 = "../TWB1_genotyped_GP_v20251211_n27652",
         TWB2 = "../TWB2_genotyped_GP_v20251211_n138615")
samples <- "../lab_info/TWB_sample_revised_PostQC.csv"
out <- "Output"
dir.create(out, showWarnings = FALSE)
unlink(file.path(out, c("Prepared", "KING.done", "QC.done")))

# Step 1: 核對 PostQC 樣本，保留 Release_No 和 LabID 的前導零
cols <- c("Release_No", "Cohort", "Array", "LabID")
x <- read.csv(
  samples,
  header = TRUE,
  colClasses = "character",
  na.strings = c("", "NA"),
  check.names = FALSE,
  row.names = NULL
)

# 依欄名取值，略過 write.csv 額外寫入的列號
if (!all(cols %in% names(x)) || anyDuplicated(names(x)[names(x) %in% cols]))
  stop("Check PostQC columns: ", paste(cols, collapse = ", "))
x <- x[, cols, drop = FALSE]

groups <- c("Training", "Validation", "Testing")
x$Cohort <- groups[match(tolower(trimws(x$Cohort)), tolower(groups))]
stopifnot(ncol(x) == 4, !anyNA(x), all(nzchar(x$Release_No)), all(nzchar(x$LabID)),
          !anyDuplicated(x$Release_No), !anyDuplicated(x$LabID),
          !any(grepl("[[:space:]]", x$LabID)), setequal(x$Cohort, groups),
          all(x$Array == ifelse(x$Cohort == "Testing", "TWB1", "TWB2")))

# Step 2: 依晶片取出 LabID，從 PSAM 保留原始 FID 和 IID
snps <- list()
for (chip in names(twb)) {
  prefix <- file.path(twb[chip], "SNP_QC/Harmonization", paste0(chip, "_F_SNPQC06_refassigned"))
  ids <- x$LabID[x$Array == chip]
  
  psam <- fread(paste0(prefix, ".psam"), colClasses = "character", data.table = FALSE)
  names(psam) <- sub("^#", "", names(psam))
  if (!"FID" %in% names(psam)) psam$FID <- "0"
  if (anyDuplicated(psam$IID) || !all(ids %in% psam$IID)) stop(chip, ": Check LabID and PSAM")
  keep <- psam[psam$IID %in% ids, c("FID", "IID"), drop = FALSE]
  names(keep) <- c("#FID", "IID")
  fwrite(keep, file.path(out, paste0(chip, ".keep")), sep = "\t")
  
  # 先用原始 ID 比對批次清單，再用校正後的 GRCh38 座標建立共同 SNP ID
  v <- fread(paste0(prefix, ".pvar"), skip = "#CHROM", colClasses = "character",
             select = c("#CHROM","POS","ID","REF","ALT"), data.table = FALSE)
  v$CHR <- sub("^chr", "", v[["#CHROM"]])
  site <- paste(v$CHR, v$POS, sep = ":")
  duplicate <- duplicated(site) | duplicated(site, fromLast = TRUE) |
    duplicated(v$ID) | duplicated(v$ID, fromLast = TRUE)
  bases <- c("A","C","G","T")
  pass <- !duplicate & v$CHR %in% as.character(1:22) &
    v$REF %in% bases & v$ALT %in% bases & v$REF != v$ALT &
    chartr("ACGT", "TGCA", v$REF) != v$ALT
  
  snps[[chip]] <- paste(site[pass], v$REF[pass], v$ALT[pass], sep = ":")
  cat(chip, "samples:", length(ids), "SNPs:", sum(pass), "\n")
}

# Step 3: 只保留兩張晶片 CHR:POS:REF:ALT 完全相同的 SNP
common <- intersect(snps$TWB1, snps$TWB2)
if (!length(common)) stop("No shared GRCh38 SNPs. Check batch IDs and harmonization.")
writeLines(common, file.path(out, "common.id"))
fwrite(x, file.path(out, "samples.tsv"), sep = "\t")
cat("Common SNPs:", length(common), "\n")
