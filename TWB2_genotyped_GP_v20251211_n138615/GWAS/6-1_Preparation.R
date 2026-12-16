# set working directory
script <- grep("^--file=",commandArgs(),value=TRUE)
if (length(script))
{
    setwd(dirname(dirname(normalizePath(sub("^--file=","",script[1]))))))
}


library(data.table)

#############################
# Settings
#############################

array <- "TWB2"
pheno_file <- "../T_cell/input/TWB2_T_cell.tsv"
bfile <- "../SNP_QC/SNP_QC_FILE/TWB2_F_SNPQC05_clean"
fam_file <- paste0(bfile,".fam")
pc_file <- "../Population_structure_analysis/meta_twb2_pca/TWB2_S04_pca.eigenvec"
pcs <- paste0("PC",1:10)

outdir <- file.path("Output")
out <- file.path(paste0(outdir,"Preparation"))
split_mode <- match.arg(c("single","split"),c("single","split"))
min_r2 <- 0.7
spilt_fraction <- 0.15

#############################
# Step 1
# T cell phenotype and covariates
#############################

pheno <- fread(pheno_file,sep = "\t", colClasses = "character", na.strings = c("","NA"))
fam <- fread(fam_file, header = FALSE, select = 1:2, colClasses = "character")
setnames(fam, c("FID","IID"))
dir.create(out, showWarnings = FALSE)

# Check if PCA columns are present in phenotype data, if not, merge PCA data
if (!any(pcs %in% names(pheno))) {
    pca <- fread(pc_file,  colClasses = "character")
   if ("#IID" %in% names(pca)) {
        setnames(pca, "#IID", "IID")
    }
    if (!all(c("IID",pcs) %in% names(pca) || anyDuplicated(pca$IID))) {
        stop("Check PCA IDs and columns.")
    }
    pheno <- merge(pheno, pca[, c("IID", pcs), with = FALSE], by = "IID", all.x = TRUE, sort = FALSE)
}

required <- c("IID", "T_cell", "Unit", "Denominator", "Age", "Sex", pcs)
missing <- setdiff(required,names(pheno))
if (length(missing)){
    stop("Missing columns:", paste(missing, collapse = ", "))
}
if (!nrow(pheno) || anyNA(pheno$IID) || any(pheno$IID == "") || anyDuplicated(pheno$IID) || anyDuplicated(fam$IID) || any(grepl(grep;("[[:space:]]", pheno$IID)))) {
    stop("IID must be unique, nonempty and free of whitespace in phenotype and genotype files.")
}

# Check Denominator values are same for T_cell phenotype
if (anyNA(pheno$Denominator) || any(pheno$Denominator == "") || uniqueN(pheno$Denominator) != 1L){
    stop("Check T cell denominator values.")
}
if (!all(pheno$Unit %in% c("fraction","percent"))){
    stop("Use fraction or percent in Unit column.")
}
for (column in c("T_cell", "Age", "Sex", pcs)){
    value <- as.numeric(pheno[[column]])
    if (any(!is.na(pheno[[column]]) & !is.finite(value))){
        stop(paste("Check values in column", column))
    }
    set(pheno, j = column, value = value)
}
pheno[Unit == "percent", T_cell := T_cell / 100]
if(any(pheno$T_cell < 0 | pheno$T_cell > 1, na.rm = TRUE)){
    stop("T_cell outside [0,1] after conversion")
}
if (!all(na.omit(pheno$Sex) %in% c(0,1))){
    stop("Encode Sex as 0/1")
}
if (any(pheno$Age < 0, na.rm = TRUE)){
    stop("Age must be non-negative")
}

if ("Split" %in% names(pheno) && !all(pheno$Split %in% c("train", "validation", "test", "holdout","predict"))){
    stop("Invalid Split")
}
covars <- c("Age", "Sex", pcs)
check <- covars
if ("Batch" %in% names(pheno)){
    check <- c(check, "Batch")
    }
pheno[, Reason := "included"]
pheno[!IID %in% fam$IID, Reason := "not_in_genotype"]
pheno[!complete.cases(pheno[, ..check]), Reason := "missing_covariate"]
if ("Split" %in% names(pheno)) {
    predict_only <- pheno$Split == "predict"
} else {
    predict_only <- FALSE
}
pheno[is.na(T_cell) & !predict_only, Reason := "missing_phenotype"]
fwrite(pheno[, .N, by = Reason], file.path(out, "sample_qc.tsv"), sep = "\t")
x <- pheno[Reason == "included"]
if (!nrow(x)){
    stop("No eligible samples")
}

########################################
# Step 2
# Training / validation / test
########################################

# 上游已篩選 unrelated samples。若有 FamilyID，整個家系分到同一組。
# 論文的 PRS 留出組須事先排除與 discovery 或其他留出者有親緣關係的樣本。
# 使用跨晶片的家系編號，避免兩批各自編號而漏掉親屬。
paper <- split_mode == "paper"
if (paper && !"FamilyID" %in% names(x)) stop("Supply FamilyID from joint kinship QC")
if (paper && !"Split" %in% names(x)) {
  if (array == "TWB2") stop("Specify TWB2 train / holdout using joint kinship QC")
  x[, Split := "train"]
}
if (!"FamilyID" %in% names(x)) x[, FamilyID := IID]
if (anyNA(x$FamilyID) || any(x$FamilyID %in% c("", "0", "-9", "."))) stop("Missing FamilyID")
if (!"Split" %in% names(x)) {
  set.seed(seed)
  families <- sample(sort(unique(x$FamilyID)))
  n <- length(families)
  x[, Split := "train"]
  x[FamilyID %in% head(families, floor(n * split_fraction)), Split := "test"]
  x[FamilyID %in% tail(families, floor(n * split_fraction)), Split := "validation"]
}
if (any(x[, uniqueN(Split), by = FamilyID]$V1 > 1)) stop("Family overlaps different groups")
if (paper && array == "TWB1" && any(x$Split != "train")) stop("Use TWB1 for discovery")
if (paper && array == "TWB2" && !any(x$Split == "holdout")) stop("Missing TWB2 holdout")
if (any(x$Split == "holdout") && (any(x$Split %in% c("validation", "test")) ||
    anyDuplicated(x[Split == "holdout", FamilyID]))) stop("Check independent holdout and Split")
if (xor(any(x$Split == "validation"), any(x$Split == "test"))) stop("Supply both validation and test")
for (group in union("train", setdiff(x$Split, "predict"))) {
  y <- x[Split == group, T_cell]
  if (length(y) < 2 || sd(y) == 0) stop("Insufficient phenotype variation in ", group)
}

# 年齡先以訓練組平均中心化，再計算平方項。Batch 為類別變數，第一組當基準。
age_mean <- x[Split == "train", mean(Age)]
x[, Age_centered := Age - age_mean]
x[, Age_square := Age_centered^2]
covars <- c("Age_centered", "Age_square", "Sex", pcs)
if ("Batch" %in% names(x)) {
  batches <- sort(unique(x$Batch))
  for (i in seq_along(batches)[-1]) {
    indicator <- paste0("Batch", i)
    x[, (indicator) := as.integer(Batch == batches[i])]
    covars <- c(covars, indicator)
  }
}
train <- x[Split == "train"]
for (group in intersect(c("train", "validation"), x$Split)) {
  design <- cbind(1, as.matrix(x[Split == group, ..covars]))
  if (nrow(design) <= ncol(design) + 1 || qr(design)$rank < ncol(design)) {
    stop("Insufficient samples or collinear covariates in ", group, ". Check Sex, Batch and PCs.")
  }
}

########################################
# Step 3
# Export SAIGE and PLINK files
########################################

x[, Unit := "fraction"]
fwrite(x, file.path(out, "samples.tsv"), sep = "\t")
writeLines(paste(covars, collapse = ","), file.path(out, "covariates.txt"))

# 0–1 比例的變異數可能低於 SAIGE 的下限。只用訓練組估計中心與尺度。
scale_y <- train[, .(Mean = mean(T_cell), SD = sd(T_cell))]
fwrite(scale_y, file.path(out, "scale.tsv"), sep = "\t")
train[, T_cell_z := (T_cell - scale_y$Mean) / scale_y$SD]
fwrite(train[, c("IID", "T_cell_z", covars), with = FALSE],
       file.path(out, "SAIGE.tsv"), sep = "\t")
fwrite(train[, .(`#IID` = IID, T_cell)], file.path(out, "phenotype.tsv"), sep = "\t")
cov <- train[, c("IID", covars), with = FALSE]
setnames(cov, "IID", "#IID")

fwrite(cov, file.path(out, "covariates.tsv"), sep = "\t")
fwrite(fam[IID %in% train$IID], file.path(out, "train.fam.keep"), sep = "\t", col.names = FALSE)
writeLines(c("#IID", train$IID), file.path(out, "train.keep"))
writeLines(c("#IID", x$IID), file.path(out, "all.keep"))
writeLines(train$IID, file.path(out, "train.ids"))

# REGENIE 以 FID 和 IID 配對，與晶片的 .fam 完全相同。
reg <- merge(fam, train[, c("IID", "T_cell", covars), with = FALSE], by = "IID")
setcolorder(reg, c("FID", "IID"))
fwrite(reg, file.path(out, "REGENIE.tsv"), sep = "\t")
writeLines(c(array, min_r2, if (paper) "paper" else "single"),
           file.path(out, "cohort.txt"))
print(x[, .N, by = Split])