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
x <- fread(samples, select = cols, colClasses = "character", na.strings = c("", "NA"))
x[, Array := toupper(Array)]
x[Array %in% c("1","2"), Array := paste0("TWB", Array)]
groups <- c("Training", "Validation", "Testing")
x[, Cohort := groups[match(tolower(Cohort), tolower(groups))]]
stopifnot(ncol(x) == 4, !anyNA(x), all(nzchar(x$Release_No)), all(nzchar(x$LabID)),
          !anyDuplicated(x$Release_No), !anyDuplicated(x$LabID),
          !any(grepl("[[:space:]]", x$LabID)), setequal(x$Cohort, groups),
          all(x$Array == ifelse(x$Cohort == "Testing", "TWB1", "TWB2")))

# Step 2: 用原本的 SNP ID 篩選各晶片通過 Batch QC 的 SNP
snps <- list()
for (chip in names(twb)) {
  prefix <- file.path(twb[chip], "SNP_QC/Harmonization", paste0(chip, "_F_SNPQC06_refassigned"))
  batch <- file.path(twb[chip], "Batch-level_SNP_QC/intersect_snps_chrpos_refalt.id")
  ids <- x[Array == chip, LabID]
  psam <- fread(paste0(prefix, ".psam"), colClasses = "character")
  setnames(psam, sub("^#", "", names(psam)))
  if (!"FID" %in% names(psam)) psam[, FID := "0"]
  if (anyDuplicated(psam$IID) || !all(ids %in% psam$IID)) stop(chip, ": Check LabID and PSAM")
  fwrite(psam[IID %in% ids, .(`#FID` = FID, IID)], file.path(out, paste0(chip, ".keep")), sep = "\t")

  v <- fread(paste0(prefix, ".pvar"), skip = "#CHROM", colClasses = "character",
             select = c("#CHROM","POS","ID","REF","ALT"))
  setnames(v, "#CHROM", "CHR")
  v[, CHR := sub("^chr", "", CHR)]
  v[, site := paste(CHR, POS, sep = ":")]
  v <- v[!duplicated(site) & !duplicated(site, fromLast = TRUE) &
         !duplicated(ID) & !duplicated(ID, fromLast = TRUE)]
  v <- v[ID %chin% readLines(batch) & CHR %in% as.character(1:22) &
         REF %in% c("A","C","G","T") & ALT %in% c("A","C","G","T") &
         REF != ALT & chartr("ACGT","TGCA",REF) != ALT]

  # TWB1 liftOver 後舊 ID 仍可能是 hg19，改用校正後的 GRCh38 座標和等位基因
  snps[[chip]] <- v[, paste(site, REF, ALT, sep = ":")]
  cat(chip, "samples:", length(ids), "SNPs:", nrow(v), "\n")
}

# Step 3: 只保留兩張晶片 CHR:POS:REF:ALT 完全相同的 SNP
common <- intersect(snps$TWB1, snps$TWB2)
if (!length(common)) stop("No shared GRCh38 SNPs. Check batch IDs and harmonization.")
writeLines(common, file.path(out, "common.id"))
fwrite(x, file.path(out, "samples.tsv"), sep = "\t")
writeLines(unname(tools::md5sum(c(samples, file.path(out, "samples.tsv")))), file.path(out, "Prepared"))
cat("Common SNPs:", length(common), "\n")
