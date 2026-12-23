library(dplyr)
setwd("/SATA2TB/Taiwan_Biobank/lab_info")

# Read Data
TWB_status <- read.csv2("TWB_sample_revised_PreQC.csv",header = TRUE,sep = ",")
head(TWB_status)

TWB1_Sample <- read.csv2("TWB1_sample_QC_status.csv",header = TRUE, sep = ",")
TWB2_Sample <- read.csv2("TWB2_sample_QC_status.csv",header = TRUE, sep = ",")
head(TWB1_Sample)
head(TWB2_Sample)

# Add TWB status
TWB_status <- TWB_status %>%
  mutate(
    Status = case_when(
      LabID %in% TWB1_Sample$X ~ 
        TWB1_Sample$Final_Status[match(LabID, TWB1_Sample$X)],
      LabID %in% TWB2_Sample$X ~ 
        TWB2_Sample$Final_Status[match(LabID, TWB2_Sample$X)],
      TRUE ~ "Not found"
    )
  )

TWB_status <- TWB_status %>%
  mutate(
    Revised_Keep_2 = case_when(
      Status == "Exclude" ~ FALSE,
      Cohort == "Training" & Status %in% c("Relation", "Unrelation") ~ TRUE,
      Cohort %in% c("Testing", "Validation") &
        Status == "Unrelation" ~ TRUE,
      TRUE ~ FALSE
    )
  )

TWB_status_post <- TWB_status %>% 
  filter(Revised_Keep_2 == TRUE) %>% 
  select(Release_No, Cohort, Array, LabID)

head(TWB_status_post)
table(TWB_status_post$Cohort)
table(TWB_status$Revised_Keep,TWB_status$Status)

write.csv(
  TWB_status,
  "TWB_sample_revised_PreQC.csv"
)

write.csv(
  TWB_status_post,
  "TWB_sample_revised_PostQC.csv"
)
  