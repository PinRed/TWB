# Settings
setwd("/SATA2TB/Taiwan_Biobank/Cross-cohort-relatedness")
library(data.table)

out <- "Output"
samples <- "../lab_info/TWB_sample_revised_PostQC.csv"
groups <- c("Training", "Testing", "Validation")
kinship <- 0.0884
duplicate <- 0.354
unlink(file.path(out, "QC.done"))

# Step 1: 核對分組名單及 Joint KING 結果，只有表頭代表 0 對
inputs <- c(samples, file.path(out, "samples.tsv"))
stopifnot(identical(readLines(file.path(out, "Prepared")), unname(tools::md5sum(inputs))),
          identical(scan(file.path(out, "KING.done"), quiet = TRUE), kinship))
x <- fread(file.path(out, "samples.tsv"), colClasses = "character")
fam <- fread(file.path(out, "joint.fam"), header = FALSE, select = 2, colClasses = "character")[[1]]
stopifnot(!anyDuplicated(fam), !anyDuplicated(x$LabID), setequal(fam, x$LabID),
          setequal(groups, x$Cohort))
pairs <- fread(file.path(out, "KING.kin0"), colClasses = "character")
stopifnot(identical(names(pairs), c("#IID1","IID2","NSNP","KINSHIP")))
# 比對 PLINK log，避免將中斷或截斷的 .kin0 誤認為沒有親屬
log_text <- paste(readLines(file.path(out, "KING.log")), collapse = " ")
pattern <- "--king-table-filter: +([0-9]+) relationships? reported +[(]([0-9]+) filtered out[)]"
numbers <- regmatches(log_text, regexec(pattern, log_text))[[1]]
if (length(numbers) != 3 || as.numeric(numbers[2]) != nrow(pairs) ||
    sum(as.numeric(numbers[2:3])) != choose(nrow(x), 2)) stop("Check KING.log and KING.kin0 pair counts")
setnames(pairs, "#IID1", "IID1")
pairs[, `:=`(NSNP = as.integer(NSNP), KINSHIP = as.numeric(KINSHIP))]
i <- match(pairs$IID1, x$LabID)
j <- match(pairs$IID2, x$LabID)
stopifnot(!anyNA(c(i,j)), all(i != j), all(pairs$NSNP > 0),
          all(is.finite(pairs$KINSHIP)), all(pairs$KINSHIP >= kinship))
pairs[, `:=`(Cohort1 = x$Cohort[i], Cohort2 = x$Cohort[j], Duplicate_or_MZ = KINSHIP >= duplicate)]

# Step 2: 保留全部 Training，只排除與 Training 有親緣的 Testing、Validation
# 同組及 Testing × Validation 僅標註，包含疑似重複樣本或同卵雙胞胎
keep_class <- "Training"
cross <- pairs[, xor(Cohort1 == keep_class, Cohort2 == keep_class)]
pairs[, Action := fifelse(cross, "Exclude", "Flag_only")]
pairs[, Exclude_LabID := fifelse(cross, fifelse(Cohort1 == keep_class, IID2, IID1), NA_character_)]

# 同一人可能對應多位 Training 親屬，名單只排除一次
links <- pairs[cross, .(LabID = Exclude_LabID,
                        Kept_LabID = fifelse(Cohort1 == keep_class, IID1, IID2), KINSHIP)]
keep <- !x$LabID %in% links$LabID

# Step 3: 確認 Training 全數保留，Training × Testing 及 Training × Validation 皆為 0 對
pairs[, Both_kept := keep[i] & keep[j]]
stopifnot(all(keep[x$Cohort == keep_class]), !any(cross & pairs$Both_kept))
counts <- x[, .(Before = .N, Removed = sum(!keep[.I]), After = sum(keep[.I])), by = Cohort]
idx <- match(pairs$Cohort1, groups)
idy <- match(pairs$Cohort2, groups)
summary <- CJ(Group1 = 1:3, Group2 = 1:3)[Group1 <= Group2]
summary[, `:=`(Before = 0L, After = 0L)]
if (nrow(pairs)) {
  totals <- pairs[, .(Before = .N, After = sum(Both_kept)),
                  by = .(Group1 = pmin(idx, idy), Group2 = pmax(idx, idy))]
  summary[totals, on = .(Group1, Group2), `:=`(Before = i.Before, After = i.After)]
}
summary[, `:=`(Group1 = groups[Group1], Group2 = groups[Group2])]
summary[, Action := fifelse(xor(Group1 == keep_class, Group2 == keep_class), "Exclude", "Flag_only")]
print(counts)
print(summary)
fwrite(summary, file.path(out, "pair_summary.tsv"), sep = "\t")
fwrite(counts, file.path(out, "sample_summary.tsv"), sep = "\t")
fwrite(pairs, file.path(out, "pairs.tsv"), sep = "\t")

# Step 4: excluded.tsv 列出親緣最高的 Training 樣本，完整配對保留在 pairs.tsv
setorder(links, LabID, -KINSHIP, Kept_LabID)
removed <- x[!keep]
removed[, Kept_LabID := links$Kept_LabID[match(LabID, links$LabID)]]
removed[, Kept_Cohort := keep_class]
fwrite(removed, file.path(out, "excluded.tsv"), sep = "\t")
if (any(counts$After == 0)) stop("An entire cohort was removed. Check the sample list and KING pairs.")
fwrite(x[keep], file.path(out, "TWB_sample_crossQC.csv"))
files <- c(samples, file.path(out, c("TWB_sample_crossQC.csv", "excluded.tsv")))
writeLines(unname(tools::md5sum(files)), file.path(out, "QC.done"))
