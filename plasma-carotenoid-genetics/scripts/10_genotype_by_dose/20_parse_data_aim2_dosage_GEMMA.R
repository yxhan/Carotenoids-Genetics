## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# metadata parsing and variants association analysis

setwd(CAROT_WORKDIR)
workdir = getwd()

list.files("./supporting_files", all.files = T)

library(readxl)
library(dplyr)
library(tibble)
library(ggplot2)
library(tidyverse)

############# read the meta data of aim2 from file that prepared from 20_parse_data_aim2.R
meta2.clean.6_0 = read.table("./Imputation_aim2/metadata_Aim2_week6_0_clean.txt", header = T)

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

########### merge with the meta/phenotype data frame and test models for all the SNPs in tdvcf
# alpha_Carotene_6_0
# test
meta_vcf_1 = merge(meta2.clean.6_0, tdvcf_1[, c(1,3)], by.x = "screener2_pptid", by.y = "ID")
lm.1 = lm(formula = log2_alpha_Carotene_6_0 ~
            `1:1022037:C:T` + `1:1022037:C:T` * track_tx_group + log2_alpha_Carotene_0 +
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3,
          data = meta_vcf_1)
summary(lm.1)
# Extract the coefficients and statistics for the specified lines
coef_summary = summary(lm.1)$coefficients[c("`1:1022037:C:T`1", "`1:1022037:C:T`2"), ]
# View the extracted coefficients and statistics
print(coef_summary)

########################################################
meta_vcf_1 = merge(meta2.clean.6_0, tdvcf_1, by.x = "screener2_pptid", by.y = "ID")
# Function to process and fit a linear model for a single SNP
fit_lm_for_snp = function(snp_name) {
  # Create a formula for the linear model using the current SNP
  lm_model <- lm(formula = formula_1, data = meta_vcf_1)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

# Create an empty data frame to store p-value summaries
all_coef_summaries = data.frame(stringsAsFactors = FALSE)
snp_names <- colnames(tdvcf_1)[-1]
for (snp_name in snp_names) {
  coef_summary = fit_lm_for_snp(snp_name)
  snp_result = data.frame(SNP = snp_name,
                          ID = rownames(coef_summary),
                          Estimate = coef_summary[, "Estimate"],
                          Std_Error = coef_summary[, "Std. Error"],
                          t_value = coef_summary[, "t value"],
                          P_Value = coef_summary[, "Pr(>|t|)"])
  all_coef_summaries = rbind(all_coef_summaries, snp_result)
}
write.table(all_coef_summaries, file = output_1, sep = "\t", quote = F, row.names = F)

############################################################################################################################################################

############################## Model fomulas
formula_1 = as.formula(paste0("log2_alpha_Carotene_6_0 ~ `", 
                              snp_name, "` + `", snp_name, "` * track_tx_group + log2_alpha_Carotene_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3"))
formula_2 = as.formula(paste0("log2_Total_serumCarotenoid_6_0 ~ `", 
                              snp_name, "` + `", snp_name, "` * track_tx_group + log2_Total_serumCarotenoid_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3"))
formula_3 = as.formula(paste0("log2_beta_Cryptoxanthin_6_0 ~ `", 
                              snp_name, "` + `", snp_name, "` * track_tx_group + log2_beta_Cryptoxanthin_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3"))
formula_4 = as.formula(paste0("log2_Serumlutein_zeaxanthin_6_0 ~ `", 
                              snp_name, "` + `", snp_name, "` * track_tx_group + log2_Serumlutein_zeaxanthin_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3"))
formula_5 = as.formula(paste0("log2_Total_beta_Carotene_6_0 ~ `", 
                              snp_name, "` + `", snp_name, "` * track_tx_group + log2_Total_beta_Carotene_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3"))
formula_6 = as.formula(paste0("log2_Total_Lycopene_6_0 ~ `", 
                              snp_name, "` + `", snp_name, "` * track_tx_group + log2_Total_Lycopene_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3"))
formula_7 = as.formula(paste0("dc2_avg_vm_6_0 ~ `", 
                              snp_name, "` + `", snp_name, "` * track_tx_group + dc2_avg_vm_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3 + 
                            dc2_avg_mi + dc2_avg_hi"))

############################## output files
output_1 = "./Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_GEMMA.txt"
output_2 = "./Imputation_aim2/coefficients_summary_log2_Total_serumCarotenoid_6_0_GEMMA.txt"
output_3 = "./Imputation_aim2/coefficients_summary_log2_beta_Cryptoxanthin_6_0_GEMMA.txt"
output_4 = "./Imputation_aim2/coefficients_summary_log2_Serumlutein_zeaxanthin_6_0_GEMMA.txt"
output_5 = "./Imputation_aim2/coefficients_summary_log2_Total_beta_Carotene_6_0_GEMMA.txt"
output_6 = "./Imputation_aim2/coefficients_summary_log2_Total_Lycopene_6_0_GEMMA.txt"
output_7 = "./Imputation_aim2/coefficients_summary_dc2_avg_vm_6_0_GEMMA.txt"

############################################ Run the linear regression test
i=1
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")
fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("log2_alpha_Carotene_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + log2_alpha_Carotene_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

all_coef_summaries = data.frame(stringsAsFactors = FALSE)
snp_names = colnames(get(paste0("tdvcf_", i)))[-1]
for (snp_name in snp_names) {
  snp_result = data.frame()
  coef_summary = fit_lm_for_snp(snp_name)
  snp_result = data.frame(SNP = snp_name,
                          ID = rownames(coef_summary), 
                          Estimate = coef_summary[, "Estimate"],
                          Std_Error = coef_summary[, "Std. Error"],
                          t_value = coef_summary[, "t value"],
                          P_Value = coef_summary[, "Pr(>|t|)"])
  all_coef_summaries = rbind(all_coef_summaries, snp_result)
}
write.table(all_coef_summaries, file = get(paste0("output_", i)), sep = "\t", quote = F, row.names = F)

#
i=2
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")
fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("log2_Total_serumCarotenoid_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + log2_Total_serumCarotenoid_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

all_coef_summaries = data.frame(stringsAsFactors = FALSE)
snp_names = colnames(get(paste0("tdvcf_", i)))[-1]
for (snp_name in snp_names) {
  snp_result = data.frame()
  coef_summary = fit_lm_for_snp(snp_name)
  snp_result = data.frame(SNP = snp_name,
                          ID = rownames(coef_summary), 
                          Estimate = coef_summary[, "Estimate"],
                          Std_Error = coef_summary[, "Std. Error"],
                          t_value = coef_summary[, "t value"],
                          P_Value = coef_summary[, "Pr(>|t|)"])
  all_coef_summaries = rbind(all_coef_summaries, snp_result)
}
write.table(all_coef_summaries, file = get(paste0("output_", i)), sep = "\t", quote = F, row.names = F)

#
i=3
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")
fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("log2_beta_Cryptoxanthin_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + log2_beta_Cryptoxanthin_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

all_coef_summaries = data.frame(stringsAsFactors = FALSE)
snp_names = colnames(get(paste0("tdvcf_", i)))[-1]
for (snp_name in snp_names) {
  snp_result = data.frame()
  coef_summary = fit_lm_for_snp(snp_name)
  snp_result = data.frame(SNP = snp_name,
                          ID = rownames(coef_summary), 
                          Estimate = coef_summary[, "Estimate"],
                          Std_Error = coef_summary[, "Std. Error"],
                          t_value = coef_summary[, "t value"],
                          P_Value = coef_summary[, "Pr(>|t|)"])
  all_coef_summaries = rbind(all_coef_summaries, snp_result)
}
write.table(all_coef_summaries, file = get(paste0("output_", i)), sep = "\t", quote = F, row.names = F)

#
i=4
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")
fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("log2_Serumlutein_zeaxanthin_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + log2_Serumlutein_zeaxanthin_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

all_coef_summaries = data.frame(stringsAsFactors = FALSE)
snp_names = colnames(get(paste0("tdvcf_", i)))[-1]
for (snp_name in snp_names) {
  snp_result = data.frame()
  coef_summary = fit_lm_for_snp(snp_name)
  snp_result = data.frame(SNP = snp_name,
                          ID = rownames(coef_summary), 
                          Estimate = coef_summary[, "Estimate"],
                          Std_Error = coef_summary[, "Std. Error"],
                          t_value = coef_summary[, "t value"],
                          P_Value = coef_summary[, "Pr(>|t|)"])
  all_coef_summaries = rbind(all_coef_summaries, snp_result)
}
write.table(all_coef_summaries, file = get(paste0("output_", i)), sep = "\t", quote = F, row.names = F)


#
i=5
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")
fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("log2_Total_beta_Carotene_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + log2_Total_beta_Carotene_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}


all_coef_summaries = data.frame(stringsAsFactors = FALSE)
snp_names = colnames(get(paste0("tdvcf_", i)))[-1]
for (snp_name in snp_names) {
  snp_result = data.frame()
  coef_summary = fit_lm_for_snp(snp_name)
  snp_result = data.frame(SNP = snp_name,
                          ID = rownames(coef_summary), 
                          Estimate = coef_summary[, "Estimate"],
                          Std_Error = coef_summary[, "Std. Error"],
                          t_value = coef_summary[, "t value"],
                          P_Value = coef_summary[, "Pr(>|t|)"])
  all_coef_summaries = rbind(all_coef_summaries, snp_result)
}
write.table(all_coef_summaries, file = get(paste0("output_", i)), sep = "\t", quote = F, row.names = F)

#
i=6
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")
fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("log2_Total_Lycopene_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + log2_Total_Lycopene_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

all_coef_summaries = data.frame(stringsAsFactors = FALSE)
snp_names = colnames(get(paste0("tdvcf_", i)))[-1]
for (snp_name in snp_names) {
  snp_result = data.frame()
  coef_summary = fit_lm_for_snp(snp_name)
  snp_result = data.frame(SNP = snp_name,
                          ID = rownames(coef_summary), 
                          Estimate = coef_summary[, "Estimate"],
                          Std_Error = coef_summary[, "Std. Error"],
                          t_value = coef_summary[, "t value"],
                          P_Value = coef_summary[, "Pr(>|t|)"])
  all_coef_summaries = rbind(all_coef_summaries, snp_result)
}
write.table(all_coef_summaries, file = get(paste0("output_", i)), sep = "\t", quote = F, row.names = F)

#
i=7
meta_vcf = merge(meta2.clean.6_0, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")
fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("dc2_avg_vm_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + dc2_avg_vm_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3 + 
                            dc2_avg_mi + dc2_avg_hi")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

all_coef_summaries = data.frame(stringsAsFactors = FALSE)
snp_names = colnames(get(paste0("tdvcf_", i)))[-1]
for (snp_name in snp_names) {
  #  coef_summary <- matrix(nrow = 0, ncol = ncol(coef_summary))
  snp_result = data.frame()
  coef_summary = fit_lm_for_snp(snp_name)
  snp_result = data.frame(SNP = snp_name,
                          ID = rownames(coef_summary), 
                          Estimate = coef_summary[, "Estimate"],
                          Std_Error = coef_summary[, "Std. Error"],
                          t_value = coef_summary[, "t value"],
                          P_Value = coef_summary[, "Pr(>|t|)"])
  all_coef_summaries = rbind(all_coef_summaries, snp_result)
}
write.table(all_coef_summaries, file = get(paste0("output_", i)), sep = "\t", quote = F, row.names = F)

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

