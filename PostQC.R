setwd("/SATA2TB/Taiwan_Biobank")

sample_list <- read.csv2("TWB_sample_list_PostQC.csv",sep = ",",header = TRUE)
head(sample_list)

sample_group <- split(
  sample_list,
  list(sample_list[,3],sample_list[,2]),
  sep = "_"
)
head(sample_group)


TWB2_train <- sample_group[["TWB2_Training"]][,4]
TWB2_valid <- sample_group[["TWB2_Validation"]][,4]

TWB1_path <- "/SATA2TB/Taiwan_Biobank/TWB1_genotyped_GP_v20251211_n27652/GWAS/"
TWB2_path <- "/SATA2TB/Taiwan_Biobank/TWB2_genotyped_GP_v20251211_n138615/GWAS/"

write(TWB2_train,file = paste0(TWB2_path,"Training.txt"))
write(TWB2_valid,file = paste0(TWB2_path,"Validation.txt"))