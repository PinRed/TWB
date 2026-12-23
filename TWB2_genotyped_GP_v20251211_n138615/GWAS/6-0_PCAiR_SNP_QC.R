# Setting Path
setwd("/SATA2TB/Taiwan_Biobank/TWB2_genotyped_GP_v20251211_n138615/GWAS")

library(data.table)
library(SNPRelate)
library(GENESIS)
library(GWASTools)

# Settings

array <- "TWB2"
outdir <- file.path("Output/tmp")
threads <- 24
kinship_cutoff <- 0.0884
n_pcs <- 20

bfile <- file.path(outdir, "LD_pruned")
gds_file <- file.path(outdir, "LD_pruned.gds")
king_file <- file.path(outdir, "KING.kin0")
pc_file <- file.path(outdir, paste0(array, "_GWAS_PCA.eigenvec"))


# Read and check ID
# Use all training samples for PCAiR, including related samples
read_ids <- function(file) {
  x <- fread(file, header = FALSE, select = 1:2, colClasses = "character")
  setnames(x, c("FID", "IID"))
  if (!nrow(x) || anyNA(x) || anyDuplicated(x$IID)) stop("Check IDs in ", file)
  x
}
train <- read_ids(file.path(outdir, "candidates.keep"))
fam <- read_ids(paste0(bfile, ".fam"))

if (nrow(fsetdiff(train, fam))) stop("Some training IDs not found in genotype data.")
snps <- readLines(file.path(outdir, "LD.prune.in"))
bim <- fread(paste0(bfile, ".bim"), header = FALSE, select = 2, colClasses = "character")[[1]]
if (length(snps) < n_pcs || anyDuplicated(bim) || !setequal(snps, bim)) stop("Check LD-pruned SNPs")


## Training PCAiR 1-20
# Create GDS file
snpgdsBED2GDS(bed.fn = paste0(bfile, ".bed"), bim.fn = paste0(bfile, ".bim"), fam.fn = paste0(bfile, ".fam"), out.gdsfn = gds_file)

geno <- GdsGenotypeReader(
  filename = gds_file
)

genoData <- GenotypeData(geno)
geno.ids <- as.character(getScanID(genoData))

rm(geno)


# Read KING output
kin <- read.table(
  king_file,
  header = TRUE,
  comment.char = "",
  stringsAsFactors = FALSE
)
colnames(kin)[1:4] <- c("ID1", "ID2", "NSNP", "Kinship")

write.table(
  kin,
  file.path(outdir, "KING.king"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

# 38,920 samples
KINGmat <- kingToMatrix(
  file.path(outdir, "KING.king"),
  estimator = "Kinship",
  sample.include = geno.ids,
  verbose = TRUE
)

cat("KING matrix dimensions:",
    paste(dim(KINGmat), collapse = " x "), "\n")

cat("Non-zero entries:",
    Matrix::nnzero(KINGmat), "\n")

# 3. Check sample IDs

cat("Genotype samples:", length(geno.ids), "\n")
cat("KING samples:", nrow(KINGmat), "\n")

missing.king <- setdiff(geno.ids, rownames(KINGmat))

cat("Genotype samples missing from KING:",
    length(missing.king), "\n")

# 4. Reorder KING matrix
common.ids <- intersect(
  geno.ids,
  rownames(KINGmat)
)

KINGmat <- KINGmat[
  common.ids,
  common.ids,
  drop = FALSE
]

# 5. Run PCAiR5. PC-AiR

pc <- pcair(
  genoData,
  kinobj = KINGmat,
  divobj = NULL,
  kin.thresh = kinship_cutoff,
  num.cores = threads,
  verbose = TRUE,
  maf = 0.05,
  missing.rate = 0.01,
  algorithm = "randomized",
  eigen.cnt = n_pcs
)


### ============ 6. Output ============

# 6.1 Check PC-AiR results
pc.ids <- rownames(pc$vectors)

if (is.null(pc.ids) ||
    anyDuplicated(pc.ids) ||
    !setequal(pc.ids, geno.ids) ||
    ncol(pc$vectors) < n_pcs ||
    length(pc$values) < n_pcs ||
    pc$nsnps < n_pcs) {
  stop("Check PC-AiR results.")
}

# 6.2 Match GDS sample IDs to FAM IDs
if (setequal(pc.ids, fam$IID)) {
  key <- fam$IID
} else if (setequal(pc.ids, paste0("ID_", fam$IID))) {
  key <- paste0("ID_", fam$IID)
} else {
  stop("Sample IDs do not match between PC-AiR and FAM.")
}

# 6.3 Identify unrelated and related samples
unrel.ids <- as.character(pc$unrels)
rel.ids   <- as.character(pc$rels)

if (length(intersect(unrel.ids, rel.ids)) > 0 ||
    !setequal(c(unrel.ids, rel.ids), pc.ids)) {
  stop("Check PC-AiR sample partition.")
}

reference <- fam[key %in% unrel.ids]
related   <- fam[key %in% rel.ids]

cat("Unrelated samples:", nrow(reference), "\n")
cat("Related samples:", nrow(related), "\n")
cat("Total samples:", nrow(fam), "\n")
cat("SNPs used:", pc$nsnps, "\n")

# 6.4 Extract PC1-PC20 in original FAM order
pcs <- paste0("PC", seq_len(n_pcs))

scores <- pc$vectors[
  key,
  seq_len(n_pcs),
  drop = FALSE
]

colnames(scores) <- pcs

eigenvalues <- pc$values[seq_len(n_pcs)]

# 6.5 Standardize PCs using unrelated samples
ref_scores <- scores[key %in% unrel.ids, , drop = FALSE]

center   <- colMeans(ref_scores)
scale_pc <- apply(ref_scores, 2, sd)

if (any(!is.finite(scores)) ||
    any(!is.finite(scale_pc) | scale_pc <= 0) ||
    any(!is.finite(eigenvalues) | eigenvalues <= 0)) {
  stop("Invalid PC-AiR scores or eigenvalues.")
}

z <- scale(
  scores,
  center = center,
  scale = scale_pc
)

if (any(!is.finite(z))) {
  stop("Invalid standardized PC scores.")
}

# 6.6 Prepare GWAS covariates
result <- cbind(
  fam,
  as.data.table(z)
)

# 6.7 Prepare QC summary
qc <- data.table(
  PC          = pcs,
  Eigenvalue  = eigenvalues,
  Mean        = center,
  SD          = scale_pc,
  N_reference = nrow(reference),
  N_related   = nrow(related),
  N_total     = nrow(result),
  N_SNP       = pc$nsnps,
  Kinship     = pc$kin.thresh
)

# 6.8 Write output files
fwrite(
  reference,
  file.path(outdir, "reference.keep"),
  sep = "\t",
  col.names = FALSE
)

fwrite(
  related,
  file.path(outdir, "related.keep"),
  sep = "\t",
  col.names = FALSE
)

fwrite(
  qc,
  file.path(outdir, "PCA_summary.tsv"),
  sep = "\t"
)

fwrite(
  result,
  pc_file,
  sep = "\t"
)

# 6.9 Close GDS
close(genoData)

# 6.10 Final summary
cat("\n========== PC-AiR Completed ==========\n")
cat("Array             :", array, "\n")
cat("Unrelated samples :", nrow(reference), "\n")
cat("Related samples   :", nrow(related), "\n")
cat("Total samples     :", nrow(result), "\n")
cat("SNPs used         :", pc$nsnps, "\n")
cat("PCs exported      :", n_pcs, "\n")
cat("Kinship cutoff    :", pc$kin.thresh, "\n")
cat("Output file       :", pc_file, "\n")
cat("======================================\n")