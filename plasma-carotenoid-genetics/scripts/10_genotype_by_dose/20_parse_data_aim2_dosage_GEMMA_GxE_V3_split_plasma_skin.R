## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# metadata parsing and variants association analysis
# plotting GxE

setwd(CAROT_WORKDIR)
workdir = getwd()

list.files("./supporting_files", all.files = T)

library(readxl)
library(dplyr)
library(tibble)
library(ggplot2)
library(tidyverse)

############# read the meta data of aim2 from file that prepared from 20_parse_data_aim2.R
meta2.clean.6_0 = read.table("./Imputation_aim2/metadata_Aim2_week6_0_clean_all.txt", header = T)

############################################################################################################################################################
############ VCF file parsing
# select the SNPs for testing by the script of specific_SNP_association_analysis.sh
list.files("./Imputation_aim2", pattern = "GEMMA", all.files = T)

vcf_file_1 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumalphaCarotene.covar2.sig5x10e-4.GEMMA.vcf.txt"      
vcf_file_2 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_serumcarotenoid.covar2.sig5x10e-4.GEMMA.vcf.txt"         
vcf_file_3 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumcryptoxanthin.covar2.sig5x10e-4.GEMMA.vcf.txt"      
vcf_file_4 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumlutein_zeaxanthin.covar2.sig5x10e-4.GEMMA.vcf.txt"  
vcf_file_5 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_beta_Carotene.covar2.sig5x10e-4.GEMMA.vcf.txt"
vcf_file_6 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_Lycopene.covar2.sig5x10e-4.GEMMA.vcf.txt"     
vcf_file_7 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar2.sig5x10e-4.GEMMA.vcf.txt"

#################################### change format for multiple vcf files 
library(dplyr)

# Function to process a single VCF file
process_vcf_file <- function(vcf_file_path) {
  # Read the VCF file
  L = sub("#", "", readLines(vcf_file_path))
  dvcf = read.table(text = L, header = TRUE)
  # Columns to omit
  columns_to_omit = c("CHROM", "POS", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT")
  # Select columns to keep
  dvcf = dvcf %>% dplyr::select(-all_of(columns_to_omit))
  # Define the replacement rules and use mutate to replace values in the Genotype column
  replacement_rules = c("0/0" = 0, "0/1" = 1, "1/1" = 2)
  dvcf = dvcf %>% mutate_all(~ ifelse(. %in% names(replacement_rules), replacement_rules[.], .))
  # Transpose the entire data frame and convert it back to a data frame, clean up the col names and row names
  tdvcf = as.data.frame(t(dvcf))
  colnames(tdvcf) = tdvcf[1, ]
  tdvcf = tdvcf[-1, ]
  
  tdvcf = cbind(ID = rownames(tdvcf), tdvcf)
  rownames(tdvcf) = NULL
  
  return(tdvcf)
}

# List of VCF file paths
vcf_files = c("./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumalphaCarotene.covar2.sig5x10e-4.GEMMA.vcf.txt",
              "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_serumcarotenoid.covar2.sig5x10e-4.GEMMA.vcf.txt",
              "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumcryptoxanthin.covar2.sig5x10e-4.GEMMA.vcf.txt",
              "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumlutein_zeaxanthin.covar2.sig5x10e-4.GEMMA.vcf.txt",
              "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_beta_Carotene.covar2.sig5x10e-4.GEMMA.vcf.txt",
              "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_Lycopene.covar2.sig5x10e-4.GEMMA.vcf.txt",
              "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar2.sig5x10e-4.GEMMA.vcf.txt")

# Process each VCF file and store the results in a list
processed_vcfs = lapply(vcf_files, process_vcf_file)

# output the processed_vcfs into data frames
tdvcf_1 = processed_vcfs[[1]]
tdvcf_2 = processed_vcfs[[2]]
tdvcf_3 = processed_vcfs[[3]]
tdvcf_4 = processed_vcfs[[4]]
tdvcf_5 = processed_vcfs[[5]]
tdvcf_6 = processed_vcfs[[6]]
tdvcf_7 = processed_vcfs[[7]]

# Collapse additive genotype dosage (0/1/2; REF/REF, REF/ALT, ALT/ALT)
# into a dominant carrier variable: 0 = Non-carrier, 1/2 = Carrier
make_carrier <- function(g) {
  g <- suppressWarnings(as.numeric(as.character(g)))  # robust if stored as character
  factor(ifelse(is.na(g), NA,
                ifelse(g == 0, "Non-carrier", "Carrier")),
         levels = c("Non-carrier", "Carrier"))
}

# Optional: build nice x-axis labels from "chr:pos:REF:ALT"
carrier_axis_labels <- function(snp_id) {
  parts <- strsplit(snp_id, ":", fixed = TRUE)[[1]]
  ref <- parts[3]; alt <- parts[4]
  non <- paste0(ref, ref)
  het <- paste0(ref, alt)
  altalt <- paste0(alt, alt)
  c(paste0("Non-carrier\n(", non, ")"),
    paste0("Carrier\n(", het, "/", altalt, ")"))
}

# Extract p-values from a carrier-based GxE model
extract_p_gxe <- function(fit, carrier_term = "carrier_num", dose_term = "track_tx_group") {
  sm <- summary(fit)$coefficients
  p_geno <- sm[carrier_term, "Pr(>|t|)"]
  p_dose <- sm[dose_term, "Pr(>|t|)"]
  int_name <- paste0(carrier_term, ":", dose_term)
  p_int <- sm[int_name, "Pr(>|t|)"]
  list(p_genotype = p_geno, p_dose = p_dose, p_int = p_int)
}

############################################ get the P_value from the coefficients summary from 20_parse_data_aim2_GEMMA.R #########
output_1 = "./Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_GEMMA.txt"
output_2 = "./Imputation_aim2/coefficients_summary_log2_Total_serumCarotenoid_6_0_GEMMA.txt"
output_3 = "./Imputation_aim2/coefficients_summary_log2_beta_Cryptoxanthin_6_0_GEMMA.txt"
output_4 = "./Imputation_aim2/coefficients_summary_log2_Serumlutein_zeaxanthin_6_0_GEMMA.txt"
output_5 = "./Imputation_aim2/coefficients_summary_log2_Total_beta_Carotene_6_0_GEMMA.txt"
output_6 = "./Imputation_aim2/coefficients_summary_log2_Total_Lycopene_6_0_GEMMA.txt"
output_7 = "./Imputation_aim2/coefficients_summary_dc2_avg_vm_6_0_GEMMA.txt"

coef_summaries = read.table(output_2, header = T)
coef_summaries[grep("1:161930954:G:A", coef_summaries$ID), ]
############################################ get the P_value from the coefficients summary from 20_parse_data_aim2_GEMMA.R #########

############################################ get ALL P_value from the coefficients summary ########
########### merge with the meta/phenotype data frame and test models for all the SNPs in tdvcf

# alpha_Carotene_6_0
meta_vcf_1 = merge(meta2.clean.6_0, tdvcf_1, by.x = "screener2_pptid", by.y = "ID")
lm.1 = lm(formula = log2_alpha_Carotene_6_0 ~
            `9:134458148:G:A` + `9:134458148:G:A` * track_tx_group + log2_alpha_Carotene_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_1)
summary(lm.1)

lm.1 = lm(formula = log2_alpha_Carotene_6_0 ~
            `9:134634983:CG:TG` + `9:134634983:CG:TG` * track_tx_group + log2_alpha_Carotene_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_1)
summary(lm.1)

lm.1 = lm(formula = log2_alpha_Carotene_6_0 ~
            `10:97144833:T:C` + `10:97144833:T:C` * track_tx_group + log2_alpha_Carotene_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_1)
summary(lm.1)

# Total_serumCarotenoid_6_0
meta_vcf_2 = merge(meta2.clean.6_0, tdvcf_2, by.x = "screener2_pptid", by.y = "ID")
lm.1 = lm(formula = log2_Total_serumCarotenoid_6_0 ~
            `1:161930954:G:A` + `1:161930954:G:A` * track_tx_group + log2_Total_serumCarotenoid_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_2)
summary(lm.1)

lm.1 = lm(formula = log2_Total_serumCarotenoid_6_0 ~
            `15:59371854:CT:C` + `15:59371854:CT:C` * track_tx_group + log2_Total_serumCarotenoid_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_2)
summary(lm.1)

# beta_Cryptoxanthin_6_0
meta_vcf_3 = merge(meta2.clean.6_0, tdvcf_3, by.x = "screener2_pptid", by.y = "ID")
lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `3:118426398:T:C` + `3:118426398:T:C` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `3:118438487:A:C` + `3:118438487:A:C` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `3:118446886:T:C` + `3:118446886:T:C` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `3:118481672:G:A` + `3:118481672:G:A` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `3:118484199:C:T` + `3:118484199:C:T` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `3:118488236:A:G` + `3:118488236:A:G` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `3:118492749:G:A` + `3:118492749:G:A` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `3:118494728:C:G` + `3:118494728:C:G` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `3:118494740:T:C` + `3:118494740:T:C` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `3:118498256:T:C` + `3:118498256:T:C` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `3:118521532:T:C` + `3:118521532:T:C` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `3:118526461:T:C` + `3:118526461:T:C` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `5:125890269:G:A` + `5:125890269:G:A` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `7:25169875:AAAAG:A` + `7:25169875:AAAAG:A` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `7:25173660:C:T` + `7:25173660:C:T` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `19:893080:A:G` + `19:893080:A:G` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `19:893793:C:A` + `19:893793:C:A` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `19:893910:A:G` + `19:893910:A:G` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `19:894169:G:C` + `19:894169:G:C` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

lm.1 = lm(formula = log2_beta_Cryptoxanthin_6_0 ~
            `19:894790:G:C` + `19:894790:G:C` * track_tx_group + log2_beta_Cryptoxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_3)
summary(lm.1)

# Serumlutein_zeaxanthin_6_0
meta_vcf_4 = merge(meta2.clean.6_0, tdvcf_4, by.x = "screener2_pptid", by.y = "ID")
lm.1 = lm(formula = log2_Serumlutein_zeaxanthin_6_0 ~
            `1:147189344:T:G` + `1:147189344:T:G` * track_tx_group + log2_Serumlutein_zeaxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_4)
summary(lm.1)

lm.1 = lm(formula = log2_Serumlutein_zeaxanthin_6_0 ~
            `4:186603166:A:C` + `4:186603166:A:C` * track_tx_group + log2_Serumlutein_zeaxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_4)
summary(lm.1)

lm.1 = lm(formula = log2_Serumlutein_zeaxanthin_6_0 ~
            `4:186606135:C:T` + `4:186606135:C:T` * track_tx_group + log2_Serumlutein_zeaxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_4)
summary(lm.1)

lm.1 = lm(formula = log2_Serumlutein_zeaxanthin_6_0 ~
            `4:186612368:T:A` + `4:186612368:T:A` * track_tx_group + log2_Serumlutein_zeaxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_4)
summary(lm.1)

lm.1 = lm(formula = log2_Serumlutein_zeaxanthin_6_0 ~
            `16:51196068:T:G` + `16:51196068:T:G` * track_tx_group + log2_Serumlutein_zeaxanthin_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_4)
summary(lm.1)

# log2_Total_beta_Carotene_6_0
meta_vcf_5 = merge(meta2.clean.6_0, tdvcf_5, by.x = "screener2_pptid", by.y = "ID")
lm.1 = lm(formula = log2_Total_beta_Carotene_6_0 ~
            `9:134458148:G:A` + `9:134458148:G:A` * track_tx_group + log2_Total_beta_Carotene_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_5)
summary(lm.1)

lm.1 = lm(formula = log2_Total_beta_Carotene_6_0 ~
            `9:134634983:CG:TG` + `9:134634983:CG:TG` * track_tx_group + log2_Total_beta_Carotene_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_5)
summary(lm.1)

# log2_Total_Lycopene_6_0
meta_vcf_6 = merge(meta2.clean.6_0, tdvcf_6, by.x = "screener2_pptid", by.y = "ID")
lm.1 = lm(formula = log2_Total_Lycopene_6_0 ~
            `8:12543390:T:TA` + `8:12543390:T:TA` * track_tx_group + log2_Total_Lycopene_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_6)
summary(lm.1)

lm.1 = lm(formula = log2_Total_Lycopene_6_0 ~
            `11:35717039:G:A` + `11:35717039:G:A` * track_tx_group + log2_Total_Lycopene_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_6)
summary(lm.1)

lm.1 = lm(formula = log2_Total_Lycopene_6_0 ~
            `11:35718781:G:T` + `11:35718781:G:T` * track_tx_group + log2_Total_Lycopene_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_6)
summary(lm.1)

lm.1 = lm(formula = log2_Total_Lycopene_6_0 ~
            `11:35718782:C:T` + `11:35718782:C:T` * track_tx_group + log2_Total_Lycopene_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_6)
summary(lm.1)

lm.1 = lm(formula = log2_Total_Lycopene_6_0 ~
            `11:35733419:C:T` + `11:35733419:C:T` * track_tx_group + log2_Total_Lycopene_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_6)
summary(lm.1)

lm.1 = lm(formula = log2_Total_Lycopene_6_0 ~
            `11:35775813:A:G` + `11:35775813:A:G` * track_tx_group + log2_Total_Lycopene_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_6)
summary(lm.1)


# dc2_avg_vm_6_0
meta_vcf_7 = merge(meta2.clean.6_0, tdvcf_7, by.x = "screener2_pptid", by.y = "ID")
lm.1 = lm(formula = dc2_avg_vm_6_0 ~
            `4:57424736:G:T` + `4:57424736:G:T` * track_tx_group + dc2_avg_vm_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_7)
summary(lm.1)

lm.1 = lm(formula = dc2_avg_vm_6_0 ~
            `4:166067248:C:G` + `4:166067248:C:G` * track_tx_group + dc2_avg_vm_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_7)
summary(lm.1)

lm.1 = lm(formula = dc2_avg_vm_6_0 ~
            `6:81671405:T:TTA` + `6:81671405:T:TTA` * track_tx_group + dc2_avg_vm_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_7)
summary(lm.1)

lm.1 = lm(formula = dc2_avg_vm_6_0 ~
            `15:23780157:T:C` + `15:23780157:T:C` * track_tx_group + dc2_avg_vm_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_7)
summary(lm.1)
############################################ get ALL P_value from the coefficients summary ########

# 1 = log2_alpha_Carotene_6_0
# 2 = log2_Total_serumCarotenoid_6_0
# 3 = log2_beta_Cryptoxanthin_6_0
# 4 = log2_Serumlutein_zeaxanthin_6_0
# 5 = log2_Total_beta_Carotene_6_0
# 6 = log2_Total_Lycopene_6_0
# 7 = dc2_avg_vm_6_0

############################################ Merge datasets and plot GxE

i=1
meta_vcf_1 = merge(meta2.clean.6_0, tdvcf_1, by.x = "screener2_pptid", by.y = "ID")

# GxE
ggplot(meta_vcf_1, aes(x = factor(`9:134634983:CG:TG`), 
                       y = log2_alpha_Carotene_6_0, 
                       colour = factor(track_tx_group),
                       fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("CGCG", "CGTG", "TGTG")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr9:134634983:CG:TG, RAPGEF1) ", 
       y = "ΔLog2 Plasma α-Carotene Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.996
    P(treatment) < 2e-16
    P(genotype x treatment) = 0.988", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_alpha_Carotene_6_RAPGEF1_v2.png")


ggplot(meta_vcf_1, aes(x = factor(`10:97144833:T:C`), 
                       y = log2_alpha_Carotene_6_0, 
                       colour = factor(track_tx_group),
                       fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("TT", "TC", "CC")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr10:97144833:T:C, SORBS1) ", 
       y = "ΔLog2 Plasma α-Carotene Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.374
                    P(treatment) < 2e-16
                    P(genotype x treatment) = 0.187", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_alpha_Carotene_6_SORBS1_v2.png")

#
i=2
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")

# GxE
# with boxplot and groups
ggplot(meta_vcf, aes(x = factor(`1:161930954:G:A`), 
                     y = log2_Total_serumCarotenoid_6_0, 
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("GG", "GA", "AA", 
                              "GG", "GA", "AA", 
                              "GG", "GA", "AA")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr1:161930954:G:A, ATF6) ", 
       y = "ΔLog2 Plasma Carotenoid Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.938
                    P(treatment) < 2e-16
                    P(genotype x treatment) = 0.245", 
           hjust = 1.1, vjust = -0.2, size = 12)

ggsave("./plots/v4/log2_Total_serumCarotenoid_6_GxE_ATF6_boxplot_v2.png")

ggplot(meta_vcf, aes(x = factor(`15:59371854:CT:C`), 
                     y = log2_Total_serumCarotenoid_6_0, 
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("CTCT", "CTC", "CC")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr15:59371854:CT:C, RNF111) ", 
       y = "ΔLog2 Plasma Carotenoid Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.730
                    P(treatment) = 1.83e-13
                    P(genotype x treatment) = 0.372", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_Total_serumCarotenoid_6_GxE_RNF111_v2.png")

#
i=3
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")

# GxE
# with boxplot and groups
ggplot(meta_vcf, aes(x = factor(`3:118426398:T:C`), 
                     y = log2_beta_Cryptoxanthin_6_0, 
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("TT", "TC","CC")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr3:118426398:T:C, IGSF11) ", 
       y = "ΔLog2 Plasma Cryptoxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.838
                    P(treatment) = 0.075
                    P(genotype x treatment) = 0.516", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_v2.png")

ggplot(meta_vcf, aes(x = factor(`3:118438487:A:C`), 
                     y = log2_beta_Cryptoxanthin_6_0, 
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("AA", "AC","CC")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr3:118438487:A:C, IGSF11) ", 
       y = "ΔLog2 Plasma Cryptoxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.838
                    P(treatment) = 0.075
                    P(genotype x treatment) = 0.516", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_2_v2.png")

ggplot(meta_vcf, aes(x = factor(`3:118446886:T:C`), 
                     y = log2_beta_Cryptoxanthin_6_0,  
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("TT", "TC", 
                              "TT", "TC",
                              "TT", "TC", "CC")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr3:118446886:T:C, IGSF11) ", 
       y = "ΔLog2 Plasma Cryptoxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.838
                    P(treatment) = 0.075
                    P(genotype x treatment) = 0.516", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_3_v2.png")


ggplot(meta_vcf, aes(x = factor(`3:118481672:G:A`), 
                     y = log2_beta_Cryptoxanthin_6_0,  
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("GG", "GA","AA")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr3:118481672:G:A, IGSF11) ", 
       y = "ΔLog2 Plasma Cryptoxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.084
                    P(treatment) = 0.015
                    P(genotype x treatment) = 0.082", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_4_v2.png")


ggplot(meta_vcf, aes(x = factor(`3:118484199:C:T`), 
                     y = log2_beta_Cryptoxanthin_6_0,  
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("CC", "CT", "TT")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr3:118484199:C:T, IGSF11) ", 
       y = "ΔLog2 Plasma Cryptoxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.071
                    P(treatment) = 0.016
                    P(genotype x treatment) = 0.065", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_5_v2.png")


ggplot(meta_vcf, aes(x = factor(`3:118488236:A:G`), 
                     y = log2_beta_Cryptoxanthin_6_0,  
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("AA", "AG", "GG")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr3:118488236:A:G, IGSF11) ", 
       y = "ΔLog2 Plasma Cryptoxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.071
                    P(treatment) = 0.016
                    P(genotype x treatment) = 0.065", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_6_v2.png")


ggplot(meta_vcf, aes(x = factor(`3:118492749:G:A`), 
                     y = log2_beta_Cryptoxanthin_6_0,  
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("GG", "GA","AA")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr3:118492749:G:A, IGSF11) ", 
       y = "ΔLog2 Plasma Cryptoxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.084
                    P(treatment) = 0.015
                    P(genotype x treatment) = 0.082", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_7_v2.png")


ggplot(meta_vcf, aes(x = factor(`3:118494728:C:G`), 
                     y = log2_beta_Cryptoxanthin_6_0,  
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("CC", "CG","GG")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr3:118494728:C:G, IGSF11) ", 
       y = "ΔLog2 Plasma Cryptoxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.353
                    P(treatment) = 0.040
                    P(genotype x treatment) = 0.242", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_8_v2.png")


ggplot(meta_vcf, aes(x = factor(`3:118494740:T:C`), 
                     y = log2_beta_Cryptoxanthin_6_0,  
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("TT", "TC", "CC")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr3:118494740:T:C, IGSF11) ", 
       y = "ΔLog2 Plasma Cryptoxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.043
                    P(treatment) = 0.011
                    P(genotype x treatment) = 0.033", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_9_v2.png")

ggplot(meta_vcf, aes(x = factor(`3:118498256:T:C`), 
                     y = log2_beta_Cryptoxanthin_6_0,  
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("TT", "TC", "CC")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr3:118498256:T:C, IGSF11)", 
       y = "ΔLog2 Plasma Cryptoxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.102
                    P(treatment) = 0.021
                    P(genotype x treatment) = 0.119", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_10_v2.png")


ggplot(meta_vcf, aes(x = factor(`3:118521532:T:C`), 
                     y = log2_beta_Cryptoxanthin_6_0,  
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("TT", "TC", "CC")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr3:118521532:T:C, IGSF11) ", 
       y = "ΔLog2 Plasma Cryptoxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.353
                    P(treatment) = 0.040
                    P(genotype x treatment) = 0.242", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_11_v2.png")


ggplot(meta_vcf, aes(x = factor(`5:125890269:G:A`), 
                     y = log2_beta_Cryptoxanthin_6_0,  
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("GG", "GA", "AA")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr5:125890269:G:A, IGSF11) ", 
       y = "ΔLog2 Plasma Cryptoxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.202
                    P(treatment) = 0.504
                    P(genotype x treatment) = 0.139", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_12_v2.png")

###########################################################################################################
################################# updated for spliting mauscript template ################################# 
base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.position = c(0.5, 1.0),
    #legend.justification = "top",
    legend.direction = "horizontal",
    legend.key.size = unit(1, "mm"),
    legend.spacing.y = unit(0.5, "mm"),
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 7),
    legend.background = element_rect(fill = NA, color = NA),
    legend.box.background = element_rect(fill = NA, color = NA),
    plot.margin = margin(t = 5, r = 6, b = 5, l = 6, unit = "pt")
  )

i=3
y_max <- max(meta_vcf$log2_beta_Cryptoxanthin_6_0, na.rm = TRUE)
y_min <- min(meta_vcf$log2_beta_Cryptoxanthin_6_0, na.rm = TRUE)
y_range <- ifelse(is.finite(y_max - y_min), y_max - y_min, 1)
y_bottom <- y_min + 0.04 * y_range   # controls vertical position of P-values

snp <- "3:118481672:G:A"
# create carrier grouping (0 vs 1/2)
meta_vcf$carrier <- make_carrier(meta_vcf[[snp]])
meta_vcf$carrier_num <- ifelse(suppressWarnings(as.numeric(as.character(meta_vcf[[snp]]))) == 0, 0, 1)
meta_vcf$dose <- factor(meta_vcf$track_tx_group,
                        levels = c(0, 1, 2),
                        labels = c("Control (0 mg/d)", "Moderate (4 mg/d)", "High (8 mg/d)"))

fit <- lm(
  log2_beta_Cryptoxanthin_6_0 ~ carrier_num * track_tx_group +
    log2_beta_Cryptoxanthin_0 +
    track_tx_group + screener2_site + screener2_race +
    screener2_age + screener2_sex + dc2_avg_bmi3,
  data = meta_vcf)

p_value <- extract_p_gxe(fit, carrier_term = "carrier_num", dose_term = "track_tx_group")
p_value

p = 
  ggplot(meta_vcf, aes(x = carrier, y = log2_beta_Cryptoxanthin_6_0,
                       colour = factor(track_tx_group), fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.45) +
  geom_point(position = position_jitterdodge(jitter.width = 0.18, dodge.width = 0.5), size = 2, alpha = 0.5) +
  stat_summary(fun = mean, geom = "line",
               aes(group = factor(track_tx_group)),
               position = position_dodge(width = 0.5),
               linewidth = 0.75, show.legend = FALSE) +
  theme_classic() +
  base_theme_nc +
  scale_x_discrete(labels = carrier_axis_labels(snp)) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"),
                     labels = c("Control", "Moderate", "High"),
                     name = "Intervention Dose") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +
  labs(x = expression("Minor-allele carrier status (chr3:118481672:G:A, " * italic("IGSF11") * ")"),
       y = expression(Delta~Log[2]~Plasma~beta*"-Cryptoxanthin Concentration")) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE)) +
  annotate("text", x = Inf, y = y_bottom,
           label = paste0("P_genotype = 0.080\n",
                          "P_dose = 0.015\n",
                          "P_genotype x dose = 0.074"),
           hjust = 1.1, vjust = 0.25, size = 2.5)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_plasma_082_074.png", p, 
       width = 85, height = 60, units = "mm", dpi = 600)

# 
snp <- "3:118484199:C:T"
meta_vcf$carrier <- make_carrier(meta_vcf[[snp]])
meta_vcf$carrier_num <- ifelse(suppressWarnings(as.numeric(as.character(meta_vcf[[snp]]))) == 0, 0, 1)

fit <- lm(
  log2_beta_Cryptoxanthin_6_0 ~ carrier_num * track_tx_group +
    log2_beta_Cryptoxanthin_0 +
    track_tx_group + screener2_site + screener2_race +
    screener2_age + screener2_sex + dc2_avg_bmi3,
  data = meta_vcf)

p_value <- extract_p_gxe(fit, carrier_term = "carrier_num", dose_term = "track_tx_group")
p_value


p = 
  ggplot(meta_vcf, aes(x = carrier, y = log2_beta_Cryptoxanthin_6_0,
                       colour = factor(track_tx_group), fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.45) +
  geom_point(position = position_jitterdodge(jitter.width = 0.18, dodge.width = 0.5), size = 2, alpha = 0.5) +
  stat_summary(fun = mean, geom = "line",
               aes(group = factor(track_tx_group)),
               position = position_dodge(width = 0.5),
               linewidth = 0.75, show.legend = FALSE) +
  theme_classic() +
  base_theme_nc +
  scale_x_discrete(labels = carrier_axis_labels(snp)) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"),
                     labels = c("Control", "Moderate", "High"),
                     name = "Intervention Dose") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +
  labs(x = expression("Minor-allele carrier status (chr3:118484199:C:T, " * italic("IGSF11") * ")"),
       y = expression(Delta~Log[2]~Plasma~beta*"-Cryptoxanthin Concentration")) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE)) +
  annotate("text", x = Inf, y = y_bottom,
           label = paste0("P_genotype = 0.100\n",
                          "P_dose = 0.016\n",
                          "P_genotype x dose = 0.084"),
           hjust = 1.1, vjust = 0.25, size = 2.5)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_plasma_065_084_supp.png", p, 
       width = 85, height = 60, units = "mm", dpi = 600)

#
snp <- "3:118488236:A:G"
meta_vcf$carrier <- make_carrier(meta_vcf[[snp]])
meta_vcf$carrier_num <- ifelse(suppressWarnings(as.numeric(as.character(meta_vcf[[snp]]))) == 0, 0, 1)

fit <- lm(
  log2_beta_Cryptoxanthin_6_0 ~ carrier_num * track_tx_group +
    log2_beta_Cryptoxanthin_0 +
    track_tx_group + screener2_site + screener2_race +
    screener2_age + screener2_sex + dc2_avg_bmi3,
  data = meta_vcf)

p_value <- extract_p_gxe(fit, carrier_term = "carrier_num", dose_term = "track_tx_group")
p_value

p = 
  ggplot(meta_vcf, aes(x = carrier, y = log2_beta_Cryptoxanthin_6_0,
                       colour = factor(track_tx_group), fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.45) +
  geom_point(position = position_jitterdodge(jitter.width = 0.18, dodge.width = 0.5), size = 2, alpha = 0.5) +
  stat_summary(fun = mean, geom = "line",
               aes(group = factor(track_tx_group)),
               position = position_dodge(width = 0.5),
               linewidth = 0.75, show.legend = FALSE) +
  theme_classic() +
  base_theme_nc +
  scale_x_discrete(labels = carrier_axis_labels(snp)) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"),
                     labels = c("Control", "Moderate", "High"),
                     name = "Intervention Dose") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +
  labs(x = expression("Minor-allele carrier status (chr3:118488236:A:G, " * italic("IGSF11") * ")"),
       y = expression(Delta~Log[2]~Plasma~beta*"-Cryptoxanthin Concentration")) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE)) +
  annotate("text", x = Inf, y = y_bottom,
           label = paste0("P_genotype = 0.100\n",
                          "P_dose = 0.016\n",
                          "P_genotype x dose = 0.084"),
           hjust = 1.1, vjust = 0.25, size = 2.5)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_plasma_065_084.png", p, 
       width = 85, height = 60, units = "mm", dpi = 600)

#
snp <- "3:118492749:G:A"
meta_vcf$carrier <- make_carrier(meta_vcf[[snp]])
meta_vcf$carrier_num <- ifelse(suppressWarnings(as.numeric(as.character(meta_vcf[[snp]]))) == 0, 0, 1)

fit <- lm(
  log2_beta_Cryptoxanthin_6_0 ~ carrier_num * track_tx_group +
    log2_beta_Cryptoxanthin_0 +
    track_tx_group + screener2_site + screener2_race +
    screener2_age + screener2_sex + dc2_avg_bmi3,
  data = meta_vcf)

p_value <- extract_p_gxe(fit, carrier_term = "carrier_num", dose_term = "track_tx_group")
p_value

p = 
  ggplot(meta_vcf, aes(x = carrier, y = log2_beta_Cryptoxanthin_6_0,
                       colour = factor(track_tx_group), fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.45) +
  geom_point(position = position_jitterdodge(jitter.width = 0.18, dodge.width = 0.5), size = 2, alpha = 0.5) +
  stat_summary(fun = mean, geom = "line",
               aes(group = factor(track_tx_group)),
               position = position_dodge(width = 0.5),
               linewidth = 0.75, show.legend = FALSE) +
  theme_classic() +
  base_theme_nc +
  scale_x_discrete(labels = carrier_axis_labels(snp)) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"),
                     labels = c("Control", "Moderate", "High"),
                     name = "Intervention Dose") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +
  labs(x = expression("Minor-allele carrier status (chr3:118492749:G:A, " * italic("IGSF11") * ")"),
       y = expression(Delta~Log[2]~Plasma~beta*"-Cryptoxanthin Concentration")) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE)) +
  annotate("text", x = Inf, y = y_bottom,
           label = paste0("P_genotype = 0.080\n",
                          "P_dose = 0.015\n",
                          "P_genotype x dose = 0.074"),
           hjust = 1.1, vjust = 0.25, size = 2.5)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_plasma_082_074.png", p, 
       width = 85, height = 60, units = "mm", dpi = 600)

#
snp <- "3:118494740:T:C"
meta_vcf$carrier <- make_carrier(meta_vcf[[snp]])
meta_vcf$carrier_num <- ifelse(suppressWarnings(as.numeric(as.character(meta_vcf[[snp]]))) == 0, 0, 1)

fit <- lm(
  log2_beta_Cryptoxanthin_6_0 ~ carrier_num * track_tx_group +
    log2_beta_Cryptoxanthin_0 +
    track_tx_group + screener2_site + screener2_race +
    screener2_age + screener2_sex + dc2_avg_bmi3,
  data = meta_vcf)

p_value <- extract_p_gxe(fit, carrier_term = "carrier_num", dose_term = "track_tx_group")
p_value

p = 
  ggplot(meta_vcf, aes(x = carrier, y = log2_beta_Cryptoxanthin_6_0,
                       colour = factor(track_tx_group), fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.45) +
  geom_point(position = position_jitterdodge(jitter.width = 0.18, dodge.width = 0.5), size = 2, alpha = 0.5) +
  stat_summary(fun = mean, geom = "line",
               aes(group = factor(track_tx_group)),
               position = position_dodge(width = 0.5),
               linewidth = 0.75, show.legend = FALSE) +
  theme_classic() +
  base_theme_nc +
  scale_x_discrete(labels = carrier_axis_labels(snp)) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"),
                     labels = c("Control", "Moderate", "High"),
                     name = "Intervention Dose") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +
  labs(x = expression("Minor-allele carrier status (chr3:118494740:T:C, " * italic("IGSF11") * ")"),
       y = expression(Delta~Log[2]~Plasma~beta*"-Cryptoxanthin Concentration")) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE)) +
  annotate("text", x = Inf, y = y_bottom,
           label = paste0("P_genotype = 0.078\n",
                          "P_dose = 0.012\n",
                          "P_genotype x dose = 0.055"),
           hjust = 1.1, vjust = 0.25, size = 2.5)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_IGSF11_plasma_033_055.png", p, 
       width = 85, height = 60, units = "mm", dpi = 600)

#
snp <- "1:147189344:T:G"
meta_vcf$carrier <- make_carrier(meta_vcf[[snp]])
meta_vcf$carrier_num <- ifelse(suppressWarnings(as.numeric(as.character(meta_vcf[[snp]]))) == 0, 0, 1)

fit <- lm(
  log2_beta_Cryptoxanthin_6_0 ~ carrier_num * track_tx_group +
    log2_beta_Cryptoxanthin_0 +
    track_tx_group + screener2_site + screener2_race +
    screener2_age + screener2_sex + dc2_avg_bmi3,
  data = meta_vcf)

p_value <- extract_p_gxe(fit, carrier_term = "carrier_num", dose_term = "track_tx_group")
p_value

p = 
  ggplot(meta_vcf, aes(x = carrier, y = log2_beta_Cryptoxanthin_6_0,
                       colour = factor(track_tx_group), fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.45) +
  geom_point(position = position_jitterdodge(jitter.width = 0.18, dodge.width = 0.5), size = 2, alpha = 0.5) +
  stat_summary(fun = mean, geom = "line",
               aes(group = factor(track_tx_group)),
               position = position_dodge(width = 0.5),
               linewidth = 0.75, show.legend = FALSE) +
  theme_classic() +
  base_theme_nc +
  scale_x_discrete(labels = carrier_axis_labels(snp)) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"),
                     labels = c("Control", "Moderate", "High"),
                     name = "Intervention Dose") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +
  labs(x = expression("Minor-allele carrier status (chr1:147189344:T:G, " * italic("IGSF11") * ")"),
       y = expression(Delta~Log[2]~Plasma~beta*"-Cryptoxanthin Concentration")) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE)) +
  annotate("text", x = Inf, y = y_bottom,
           label = paste0("P_genotype = 0.954\n",
                          "P_dose = 0.171\n",
                          "P_genotype x dose = 0.790"),
           hjust = 1.1, vjust = 0.25, size = 2.5)

ggsave("./plots/v4/log2_beta_Cryptoxanthin_6_GxE_GJA5_plasma_055_079.png", p, 
       width = 85, height = 60, units = "mm", dpi = 600)




################################# updated for spliting mauscript template #################################
###########################################################################################################

# 4 = log2_Serumlutein_zeaxanthin_6_0
i=4
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")

ggplot(meta_vcf, aes(x = factor(`1:147189344:T:G`), 
                     y = log2_Serumlutein_zeaxanthin_6_0,  
                     colour = factor(track_tx_group),
                     fill = factor(track_tx_group))) +
  geom_boxplot(alpha = 0.5, position = position_dodge(width = 0.5), width = 0.5) + 
  geom_point(position = position_jitter(width = 0.25, height = 0), size = 2, alpha = 0.7) +  # Allow this geom to contribute to the legend
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE, aes(group = track_tx_group), 
              size = 1, show.legend = F, position = position_dodge(width = 0.5)) +
  theme_classic() +
  scale_x_discrete(labels = c("TT", "TG", "GG")) +
  scale_color_manual(values = c("blue", "darkorange", "darkgreen"), 
                     labels = c("Control", "Moderate", "High"), 
                     name = "Intervention Dosage") +
  scale_fill_manual(values = c("blue", "darkorange", "darkgreen"), guide = "none") +  # Remove fill legend to avoid redundancy
  labs(x = "Genotypes (chr1:147189344:T:G, GJA5) ", 
       y = "ΔLog2 Plasma Lutein/Zeaxanthin Level (Week6 − Week0)") +
  theme(text = element_text(size = 32),
        axis.text.x = element_text(size = 32, angle = 0, hjust = 1),
        axis.text.y = element_text(size = 32),
        plot.title = element_text(size = 32, hjust = 0.5),
        legend.position = c(0.85, 0.85),
        legend.direction = "vertical",
        legend.box = "vertical",
        legend.spacing.x = unit(0.5, 'cm'),
        legend.spacing.y = unit(0.1, 'cm'),
        legend.text = element_text(size = 32),
        legend.title = element_text(size = 32)) +
  guides(colour = guide_legend(nrow = 4, byrow = TRUE)) +
  annotate("text", x = Inf, y = -Inf, 
           label = "P(genotype) = 0.047
                    P(treatment) = 0.151
                    P(genotype x treatment) = 0.055", 
           hjust = 1.1, vjust = -0.25, size = 12)

ggsave("./plots/v4/log2_Serumlutein_zeaxanthin_6_GxE_GJA5_v2.png")



# 5 = log2_Total_beta_Carotene_6_0
# 6 = log2_Total_Lycopene_6_0
# 7 = dc2_avg_vm_6_0


#
i=4
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")

#
i=5
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")

#
i=6
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")

#
i=7
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")

###################################################################################
list.files("./Imputation_aim2/", pattern = "GEMMA.txt", all.files = T)
##################### select the ID with SNPs for meta-analysis ###################
output_1 = "./Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_GEMMA.txt"
output_2 = "./Imputation_aim2/coefficients_summary_log2_Total_serumCarotenoid_6_0_GEMMA.txt"
output_3 = "./Imputation_aim2/coefficients_summary_log2_beta_Cryptoxanthin_6_0_GEMMA.txt"
output_4 = "./Imputation_aim2/coefficients_summary_log2_Serumlutein_zeaxanthin_6_0_GEMMA.txt"
output_5 = "./Imputation_aim2/coefficients_summary_log2_Total_beta_Carotene_6_0_GEMMA.txt"
output_6 = "./Imputation_aim2/coefficients_summary_log2_Total_Lycopene_6_0_GEMMA.txt"
output_7 = "./Imputation_aim2/coefficients_summary_dc2_avg_vm_6_0_GEMMA.txt"

# test in one file
aim2_snp_1 = read.table(output_1, header = T)
pattern = "^.*`1$"
aim2_snp_1[grepl(pattern, aim2_snp_1$ID), ] 
output_selected_1 = "./Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_GEMMA_SNP.txt"
output_selected_2 = "./Imputation_aim2/coefficients_summary_log2_Total_serumCarotenoid_6_0_GEMMA_SNP.txt"
output_selected_3 = "./Imputation_aim2/coefficients_summary_log2_beta_Cryptoxanthin_6_0_GEMMA_SNP.txt"
output_selected_4 = "./Imputation_aim2/coefficients_summary_log2_Serumlutein_zeaxanthin_6_0_GEMMA_SNP.txt"
output_selected_5 = "./Imputation_aim2/coefficients_summary_log2_Total_beta_Carotene_6_0_GEMMA_SNP.txt"
output_selected_6 = "./Imputation_aim2/coefficients_summary_log2_Total_Lycopene_6_0_GEMMA_SNP.txt"
output_selected_7 = "./Imputation_aim2/coefficients_summary_dc2_avg_vm_6_0_GEMMA_SNP.txt"

for (i in 1:7) {
  aim2_snp = read.table(get(paste0("output_", i)), header = T)
  aim2_snp_selected = aim2_snp[grepl(pattern, aim2_snp$ID), ]
  write.table(aim2_snp_selected, file = get(paste0("output_selected_", i)), sep = "\t", quote = F, row.names = F)
}

