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

#meta = read.csv("./Aim1datafile_10_1_2021.csv")
meta2 = read_excel("./supporting_files/VeggieMeterAim2_Data-10.10.2022.xlsx", sheet = "VeggieMeterAim2-GeneticsOfCarot")
names(meta2)
head(meta2)
table(meta2$redcap_event_name)
table(meta2$track_tx_group)

meta2.base = meta2[meta2$redcap_event_name == "baseline_study_vis_arm_1",]
meta2.test = meta2[meta2$redcap_event_name != "baseline_study_vis_arm_1",]

############### fill the meta2.test missing values by matching them with the record_id in meta2.base
# Create an empty data frame to store the results
df.matched = data.frame()

# Iterate through meta2.test
for (i in 1:length(meta2.test$record_id)) {
  df.test = meta2.test[i,]
  # Find matching record_id in meta2.base
  match_idx = which(meta2.base$record_id == df.test$record_id)
  
  if (length(match_idx) > 0) {
    # If there's a match, update the columns
    df.test$screener2_pptid = meta2.base$screener2_pptid[match_idx]
    df.test$screener2_site = meta2.base$screener2_site[match_idx]
    df.test$track_tx_group = meta2.base$track_tx_group[match_idx]
    df.test$screener2_sex = meta2.base$screener2_sex[match_idx]
    df.test$screener2_age = meta2.base$screener2_age[match_idx]
    df.test$screener2_race = meta2.base$screener2_race[match_idx]
    
    # Add the updated row to the matched_data data frame
    df.matched = rbind(df.matched, df.test)
  }
}

########### original data set with missing values filled and sorted by record_id
meta2.filled = rbind(meta2.base, df.matched) %>% arrange(record_id)
meta2.filled$screener2_pptid = paste0("PA", meta2.filled$screener2_pptid)

########## for generating the demographic table of the intervention cohort
meta2.filled.1 = meta2.filled[meta2.filled$screener2_site == "1", ]
meta2.filled.2 = meta2.filled[meta2.filled$screener2_site == "2", ]
meta2.filled.3 = meta2.filled[meta2.filled$screener2_site == "3", ]
table(meta2.filled.1$screener2_race)
table(meta2.filled.2$screener2_race)
table(meta2.filled.3$screener2_race)

table(meta2.filled.1$screener2_sex)
table(meta2.filled.2$screener2_sex)
table(meta2.filled.3$screener2_sex)

quantile(meta2.filled$screener2_age, probs = 0.25)
quantile(meta2.filled$screener2_age, probs = 0.75)

########### add columns for matching the phenotype/measutement with aim1 study
meta2.filled$Total_serumCarotenoid = meta2.filled[["trans-Lutein"]] + meta2.filled[["trans-Zeaxanthin"]] +  meta2.filled[["beta-Cryptoxanthin"]] + 
  meta2.filled[["Total Lycopene"]] + meta2.filled[["alpha-Carotene"]] +  meta2.filled[["Total beta-Carotene"]]

meta2.filled$Serumlutein_zeaxanthin = meta2.filled[["trans-Lutein"]] + meta2.filled[["trans-Zeaxanthin"]]

########### add columns for average Melanin and average Hemoglobin from the 3 measurements for each time point
meta2.filled$dc2_avg_mi = rowMeans(meta2.filled[, c("dc2_arm_mi1", "dc2_arm_mi2", "dc2_arm_mi3")])
meta2.filled$dc2_avg_hi = rowMeans(meta2.filled[, c("dc2_arm_hi1", "dc2_arm_hi2", "dc2_arm_hi3")])

########### exclude patients with "dropped_participan_arm_1"
dropped_ids = meta2.filled[(meta2.filled$redcap_event_name=="dropped_participan_arm_1"),]$record_id
# remove NAs
rows_with_na = apply(meta2.filled, 1, function(row) any(is.na(row)))
rows_with_na_number = which(rows_with_na)
na_ids = unique(meta2.filled[rows_with_na_number,]$record_id)

exclude_ids = c(dropped_ids, na_ids)
meta2.clean = meta2.filled %>% filter(!record_id %in% exclude_ids)

names(meta2.clean)
table(meta2.clean$screener2_pptid)
table(meta2.clean$screener2_race)
table(meta2.clean$track_tx_group) # dosage

# separate into 3 dataframes one for each time point
meta2.clean.baseline = meta2.clean[(meta2.clean$redcap_event_name == "baseline_study_vis_arm_1"),]
meta2.clean.week3 = meta2.clean[(meta2.clean$redcap_event_name == "week_3_study_visit_arm_1"),]
meta2.clean.week6 = meta2.clean[(meta2.clean$redcap_event_name == "week_6_study_visit_arm_1"),]

# t-test Melanin and Hemoglobin to determine if the baseline value or the average value will be used for the skin carotenoid model test
t.test(meta2.clean.baseline$dc2_avg_mi, meta2.clean.week6$dc2_avg_mi) # p-value = 0.9226
t.test(meta2.clean.baseline$dc2_avg_hi, meta2.clean.week6$dc2_avg_hi) # p-value = 0.1193

# column bind into a wide one for calculating
# meta2.clean.wide = cbind(meta2.clean.baseline, meta2.clean.week3, meta2.clean.week6)
# merge_columns = c("record_id", "redcap_event_name", "screener2_pptid", "screener2_site", "track_tx_group", "screener2_sex")

meta2.clean.6_0 = meta2.clean.baseline[, c("record_id", "redcap_event_name", "screener2_pptid", "screener2_site", 
                                           "track_tx_group", "screener2_sex", "dc2_avg_bmi3", "screener2_age", 
                                           "screener2_race","dc2_avg_mi", "dc2_avg_hi", "dc2_avg_vm", "Retinol", 
                                           "Total_Cholesterol")]
#
meta2.clean.6_0$log2_dc2_avg_mi = log2(meta2.clean.6_0$dc2_avg_mi)
meta2.clean.6_0$log2_dc2_avg_hi = log2(meta2.clean.6_0$dc2_avg_hi)

#
meta2.clean.6_0$Total_serumCarotenoid_0 = as.numeric(meta2.clean.baseline[["Total_serumCarotenoid"]])
meta2.clean.6_0$Total_serumCarotenoid_6 = as.numeric(meta2.clean.week6[["Total_serumCarotenoid"]])
meta2.clean.6_0$Total_serumCarotenoid_6_0 = as.numeric(meta2.clean.week6[["Total_serumCarotenoid"]]) - as.numeric(meta2.clean.baseline[["Total_serumCarotenoid"]])

meta2.clean.6_0$log2_Total_serumCarotenoid_0 = log2(meta2.clean.6_0$Total_serumCarotenoid_0)
meta2.clean.6_0$log2_Total_serumCarotenoid_6 = log2(as.numeric(meta2.clean.week6[["Total_serumCarotenoid"]]))
meta2.clean.6_0$log2_Total_serumCarotenoid_6_0 = log2(as.numeric(meta2.clean.week6[["Total_serumCarotenoid"]])) - log2(as.numeric(meta2.clean.baseline[["Total_serumCarotenoid"]]))

#
meta2.clean.6_0$Serumlutein_zeaxanthin_0 = as.numeric(meta2.clean.baseline[["Serumlutein_zeaxanthin"]])
meta2.clean.6_0$Serumlutein_zeaxanthin_6 = as.numeric(meta2.clean.week6[["Serumlutein_zeaxanthin"]])
meta2.clean.6_0$Serumlutein_zeaxanthin_6_0 = as.numeric(meta2.clean.week6[["Serumlutein_zeaxanthin"]]) - as.numeric(meta2.clean.baseline[["Serumlutein_zeaxanthin"]])

meta2.clean.6_0$log2_Serumlutein_zeaxanthin_0 = log2(meta2.clean.6_0$Serumlutein_zeaxanthin_0)
meta2.clean.6_0$log2_Serumlutein_zeaxanthin_6 = log2(as.numeric(meta2.clean.week6[["Serumlutein_zeaxanthin"]]))
meta2.clean.6_0$log2_Serumlutein_zeaxanthin_6_0 = log2(as.numeric(meta2.clean.week6[["Serumlutein_zeaxanthin"]])) - log2(as.numeric(meta2.clean.baseline[["Serumlutein_zeaxanthin"]]))

#
meta2.clean.6_0$beta_Cryptoxanthin_0 = as.numeric(meta2.clean.baseline[["beta-Cryptoxanthin"]])
meta2.clean.6_0$beta_Cryptoxanthin_6 = as.numeric(meta2.clean.week6[["beta-Cryptoxanthin"]])
meta2.clean.6_0$beta_Cryptoxanthin_6_0 = as.numeric(meta2.clean.week6[["beta-Cryptoxanthin"]]) - as.numeric(meta2.clean.baseline[["beta-Cryptoxanthin"]])

meta2.clean.6_0$log2_beta_Cryptoxanthin_0 = log2(meta2.clean.6_0$beta_Cryptoxanthin_0)
meta2.clean.6_0$log2_beta_Cryptoxanthin_6 = log2(as.numeric(meta2.clean.week6[["beta-Cryptoxanthin"]]))
meta2.clean.6_0$log2_beta_Cryptoxanthin_6_0 = log2(as.numeric(meta2.clean.week6[["beta-Cryptoxanthin"]])) - log2(as.numeric(meta2.clean.baseline[["beta-Cryptoxanthin"]]))

#
meta2.clean.6_0$Total_Lycopene_0 = as.numeric(meta2.clean.baseline[["Total Lycopene"]])
meta2.clean.6_0$Total_Lycopene_6 = as.numeric(meta2.clean.week6[["Total Lycopene"]])
meta2.clean.6_0$Total_Lycopene_6_0 = as.numeric(meta2.clean.week6[["Total Lycopene"]]) - as.numeric(meta2.clean.baseline[["Total Lycopene"]])

meta2.clean.6_0$log2_Total_Lycopene_0 = log2(meta2.clean.6_0$Total_Lycopene_0)
meta2.clean.6_0$log2_Total_Lycopene_6 = log2(as.numeric(meta2.clean.week6[["Total Lycopene"]]))
meta2.clean.6_0$log2_Total_Lycopene_6_0 = log2(as.numeric(meta2.clean.week6[["Total Lycopene"]])) - log2(as.numeric(meta2.clean.baseline[["Total Lycopene"]]))

#
meta2.clean.6_0$alpha_Carotene_0 = as.numeric(meta2.clean.baseline[["alpha-Carotene"]])
meta2.clean.6_0$alpha_Carotene_6 = as.numeric(meta2.clean.week6[["alpha-Carotene"]])
meta2.clean.6_0$alpha_Carotene_6_0 = as.numeric(meta2.clean.week6[["alpha-Carotene"]]) - as.numeric(meta2.clean.baseline[["alpha-Carotene"]])

meta2.clean.6_0$log2_alpha_Carotene_0 = log2(meta2.clean.6_0$alpha_Carotene_0)
meta2.clean.6_0$log2_alpha_Carotene_6 = log2(as.numeric(meta2.clean.week6[["alpha-Carotene"]]))
meta2.clean.6_0$log2_alpha_Carotene_6_0 = log2(as.numeric(meta2.clean.week6[["alpha-Carotene"]])) - log2(as.numeric(meta2.clean.baseline[["alpha-Carotene"]]))

#
meta2.clean.6_0$Total_beta_Carotene_0 = as.numeric(meta2.clean.baseline[["Total beta-Carotene"]])
meta2.clean.6_0$Total_beta_Carotene_6 = as.numeric(meta2.clean.week6[["Total beta-Carotene"]])
meta2.clean.6_0$Total_beta_Carotene_6_0 = as.numeric(meta2.clean.week6[["Total beta-Carotene"]]) - as.numeric(meta2.clean.baseline[["Total beta-Carotene"]])

meta2.clean.6_0$log2_Total_beta_Carotene_0 = log2(meta2.clean.6_0$Total_beta_Carotene_0)
meta2.clean.6_0$log2_Total_beta_Carotene_6 = log2(as.numeric(meta2.clean.week6[["Total beta-Carotene"]]))
meta2.clean.6_0$log2_Total_beta_Carotene_6_0 = log2(as.numeric(meta2.clean.week6[["Total beta-Carotene"]])) - log2(as.numeric(meta2.clean.baseline[["Total beta-Carotene"]]))

#
meta2.clean.6_0$dc2_avg_vm_0 = as.numeric(meta2.clean.baseline[["dc2_avg_vm"]])
meta2.clean.6_0$dc2_avg_vm_6 = as.numeric(meta2.clean.week6[["dc2_avg_vm"]])
meta2.clean.6_0$dc2_avg_vm_6_0 = as.numeric(meta2.clean.week6[["dc2_avg_vm"]]) - as.numeric(meta2.clean.baseline[["dc2_avg_vm"]])

meta2.clean.6_0$log2_dc2_avg_vm_0 = log2(meta2.clean.6_0$dc2_avg_vm_0)
meta2.clean.6_0$log2_dc2_avg_vm_6 = log2(as.numeric(meta2.clean.week6[["dc2_avg_vm"]]))
meta2.clean.6_0$log2_dc2_avg_vm_6_0 = log2(as.numeric(meta2.clean.week6[["dc2_avg_vm"]])) - log2(as.numeric(meta2.clean.baseline[["dc2_avg_vm"]]))

# output the prepared meta data file for GEMMA analysis
write.table(meta2.clean.6_0, 
            file = "./Imputation_aim2/metadata_Aim2_week6_0_clean.txt", 
            sep = "\t", quote = F, row.names = F)

write.table(meta2.clean.6_0, 
            file = "./Imputation_aim2/metadata_Aim2_week6_0_clean_all.txt", 
            sep = "\t", quote = F, row.names = F)

# separate by dosage
meta2.clean.6_0.control = meta2.clean.6_0[meta2.clean.6_0$track_tx_group == "1",]
meta2.clean.6_0.moderate = meta2.clean.6_0[meta2.clean.6_0$track_tx_group == "2",]
meta2.clean.6_0.high = meta2.clean.6_0[meta2.clean.6_0$track_tx_group == "3",]

############ check normalized distribution
names(meta2.clean.6_0.high)
table(meta2.clean.6_0.high$track_tx_group)
 ggplot(meta2.clean.6_0.high, aes(x = dc2_avg_bmi3, group = screener2_race, fill = factor(screener2_race))) + 
# ggplot(meta2.clean.6_0.high, aes(x = dc2_avg_vm, group = screener2_race, fill = factor(screener2_race))) + 
# ggplot(meta2.clean.6_0.high, aes(x = log2_dc2_avg_vm_0, group = screener2_race, fill = factor(screener2_race))) + 
# ggplot(meta2.clean.6_0.high, aes(x = log2_Total_serumCarotenoid_6_0, group = screener2_race, fill = factor(screener2_race))) + 
# ggplot(meta2.clean.6_0.high, aes(x = log2_Serumlutein_zeaxanthin_6_0, group = screener2_race, fill = factor(screener2_race))) +
# ggplot(meta2.clean.6_0.high, aes(x = log2_beta_Cryptoxanthin_6_0, group = screener2_race, fill = factor(screener2_race))) + 
# ggplot(meta2.clean.6_0.high, aes(x = log2_Total_Lycopene_6_0, group = screener2_race, fill = factor(screener2_race))) +
# ggplot(meta2.clean.6_0.high, aes(x = log2_Total_beta_Carotene_6_0, group = screener2_race, fill = factor(screener2_race))) + 
# ggplot(meta2.clean.6_0.high, aes(x = log2_alpha_Carotene_6_0, group = screener2_race, fill = factor(screener2_race))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA)
theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "right") +
  scale_fill_viridis_d(name = "Race-ethnicity")

##################################### test distribution of the variables ####################################
# Shapiro-Wilk Test
# If the p-value of the test is greater than α = .05, then the data is assumed to be normally distributed.
shapiro.test(meta2.clean.6_0.high$dc2_avg_mi)
shapiro.test(meta2.clean.6_0.high$dc2_avg_hi)
shapiro.test(meta2.clean.6_0.high$dc2_avg_vm)
shapiro.test(meta2.clean.6_0.high$dc2_avg_vm_6_0)
shapiro.test(meta2.clean.6_0.high$Total_serumCarotenoid_0)
shapiro.test(meta2.clean.6_0.high$Total_serumCarotenoid_6_0)
shapiro.test(meta2.clean.6_0.high$Serumlutein_zeaxanthin_0)
shapiro.test(meta2.clean.6_0.high$Serumlutein_zeaxanthin_6_0)
shapiro.test(meta2.clean.6_0.high$beta_Cryptoxanthin_0)
shapiro.test(meta2.clean.6_0.high$beta_Cryptoxanthin_6_0)
shapiro.test(meta2.clean.6_0.high$Total_Lycopene_0)
shapiro.test(meta2.clean.6_0.high$Total_Lycopene_6_0)
shapiro.test(meta2.clean.6_0.high$alpha_Carotene_0)
shapiro.test(meta2.clean.6_0.high$alpha_Carotene_6_0)
shapiro.test(meta2.clean.6_0.high$Total_beta_Carotene_0)
shapiro.test(meta2.clean.6_0.high$Total_beta_Carotene_6_0)

shapiro.test(meta2.clean.6_0.high$log2_dc2_avg_mi)
shapiro.test(meta2.clean.6_0.high$log2_dc2_avg_hi)
shapiro.test(meta2.clean.6_0.high$log2_dc2_avg_vm_0)
shapiro.test(meta2.clean.6_0.high$log2_dc2_avg_vm_6_0)
shapiro.test(meta2.clean.6_0.high$log2_Total_serumCarotenoid_0)
shapiro.test(meta2.clean.6_0.high$log2_Total_serumCarotenoid_6_0)
shapiro.test(meta2.clean.6_0.high$log2_Serumlutein_zeaxanthin_0)
shapiro.test(meta2.clean.6_0.high$log2_Serumlutein_zeaxanthin_6_0)
shapiro.test(meta2.clean.6_0.high$log2_beta_Cryptoxanthin_0)
shapiro.test(meta2.clean.6_0.high$log2_beta_Cryptoxanthin_6_0)
shapiro.test(meta2.clean.6_0.high$log2_Total_Lycopene_0)
shapiro.test(meta2.clean.6_0.high$log2_Total_Lycopene_6_0)
shapiro.test(meta2.clean.6_0.high$log2_alpha_Carotene_0)
shapiro.test(meta2.clean.6_0.high$log2_alpha_Carotene_6_0)
shapiro.test(meta2.clean.6_0.high$log2_Total_beta_Carotene_0)
shapiro.test(meta2.clean.6_0.high$log2_Total_beta_Carotene_6_0)

############################################################################################################################################################
############ VCF file parsing
# generate the patients list in order to organize the imputed genotyping VCF file in linux
# length(meta2.clean.6_0$screener2_pptid)
# write.table(meta2.clean.6_0$screener2_pptid, "./supporting_files/Aim2_pptid_list.txt",
#             row.names = F, col.names = F, quote = F, eol = "\n")

# select the SNPs for testing by the script of specific_SNP_association_analysis.sh
list.files("./Imputation_aim2", pattern = "vcf", all.files = T)

vcf_file_1 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumalphaCarotene.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt"      
vcf_file_2 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_serumcarotenoid.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt"         
vcf_file_3 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumcryptoxanthin.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt"      
vcf_file_4 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumlutein_zeaxanthin.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt"  
vcf_file_5 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_beta_Carotene.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt"
vcf_file_6 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_Lycopene.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt"     
vcf_file_7 = "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt"

##################################### change format for one vcf file
library(dplyr)
L = sub("#", "", readLines(vcf_file_1))
dvcf_1 = read.table(text = L, header = TRUE)
columns_to_omit = c("CHROM", "POS", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT")
dvcf_1 = dvcf_1 %>% dplyr::select(-all_of(columns_to_omit))

# Define the replacement rules and use mutate to replace values in the Genotype column
replacement_rules = c("0/0" = 0, "0/1" = 1, "1/1" = 2)
dvcf_1 = dvcf_1 %>% mutate_all(~ ifelse(. %in% names(replacement_rules), replacement_rules[.], .))

# Transpose the entire data frame and convert it back to a data frame, clean up the col names and row names
tdvcf_1 = as.data.frame(t(dvcf_1))
colnames(tdvcf_1) = tdvcf_1[1, ]
tdvcf_1 = tdvcf_1[-1, ]

tdvcf_1 = cbind(ID = rownames(tdvcf_1), tdvcf_1)
rownames(tdvcf_1) = NULL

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
vcf_files = c("./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumalphaCarotene.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt",     
              "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_serumcarotenoid.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt",        
              "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumcryptoxanthin.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt",     
              "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumlutein_zeaxanthin.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt", 
              "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_beta_Carotene.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt",
              "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_Lycopene.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt",    
              "./Imputation_aim2/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar_mds_c2.sig5x10e-4.PLINK.vcf.txt")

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

#tdvcf_1 = tdvcf_1[, 1:5]
############ merge with the meta/phenotype data frame and test models
# alpha_Carotene_6_0
# test 
meta_vcf_1 = merge(meta2.clean.6_0.high, tdvcf_1[, c(1,3)], by.x = "screener2_pptid", by.y = "ID")
lm.1 = lm(formula = log2_alpha_Carotene_6_0 ~ 
            `1:1022037:C:T` + `1:1022037:C:T` * track_tx_group + log2_alpha_Carotene_0 + 
            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3, 
          data = meta_vcf_1)
summary(lm.1)
# Extract the coefficients and statistics for the specified lines
coef_summary = summary(lm.1)$coefficients[c("`1:1022037:C:T`1", "`1:1022037:C:T`2"), ]
# View the extracted coefficients and statistics
print(coef_summary)

######################################################## for all the SNPs in tdvcf ########################################################
meta_vcf_1 = merge(meta2.clean.6_0.high, tdvcf_1, by.x = "screener2_pptid", by.y = "ID")
# Function to process and fit a linear model for a single SNP
fit_lm_for_snp = function(snp_name) {
  # Create a formula for the linear model using the current SNP
  lm_model <- lm(formula = formula_1, data = meta_vcf_1)
  # coef_summary = coef(lm_model)
  # pval_summary = summary(lm_model)$coefficients[,4]
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

# Create an empty list to store results
# all_coef_summaries <- list()
# Loop through all SNP names in tdvcf_1 (excluding the "ID" column)
# snp_names <- colnames(tdvcf_1)[-1]  # Exclude the "ID" column
# for (snp_name in snp_names) {
# coef_summary <- fit_lm_for_snp(snp_name)
# Combine the SNP name with coefficients into a single line
# coef_line <- c(snp_name, coef_summary)
# all_coef_summaries[[snp_name]] <- coef_line
# }
# lapply(all_coef_summaries, write, "./Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_list.txt", append=TRUE, ncolumns=1000)
# Write the coefficient summaries to a file
# sink("./Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_sink.txt"); print(all_coef_summaries); sink()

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
output_1 = "./Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_high.txt"
output_2 = "./Imputation_aim2/coefficients_summary_log2_Total_serumCarotenoid_6_0_high.txt"
output_3 = "./Imputation_aim2/coefficients_summary_log2_beta_Cryptoxanthin_6_0_high.txt"
output_4 = "./Imputation_aim2/coefficients_summary_log2_Serumlutein_zeaxanthin_6_0_high.txt"
output_5 = "./Imputation_aim2/coefficients_summary_log2_Total_beta_Carotene_6_0_high.txt"
output_6 = "./Imputation_aim2/coefficients_summary_log2_Total_Lycopene_6_0_high.txt"
output_7 = "./Imputation_aim2/coefficients_summary_dc2_avg_vm_6_0_high.txt"

############################################ Run the linear regression test
i=7
meta_vcf = merge(meta2.clean.6_0.high, get(paste0("tdvcf_", i)), by.x = "screener2_pptid", by.y = "ID")

fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("log2_alpha_Carotene_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + log2_alpha_Carotene_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("log2_Total_serumCarotenoid_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + log2_Total_serumCarotenoid_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("log2_beta_Cryptoxanthin_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + log2_beta_Cryptoxanthin_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("log2_Serumlutein_zeaxanthin_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + log2_Serumlutein_zeaxanthin_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("log2_Total_beta_Carotene_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + log2_Total_beta_Carotene_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

fit_lm_for_snp = function(snp_name) {
  # lm_model = lm(formula = get(paste0("formula_", i)), data = meta_vcf)
  lm_model = lm(formula = as.formula(paste0("log2_Total_Lycopene_6_0 ~ `", 
                                            snp_name, "` + `", snp_name, "` * track_tx_group + log2_Total_Lycopene_0 + 
                            track_tx_group + screener2_site + screener2_race + screener2_age + screener2_sex + dc2_avg_bmi3")), 
                data = meta_vcf)
  coef_summary = summary(lm_model)$coefficients
  return(coef_summary)
}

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
  coef_summary <- matrix(nrow = 0, ncol = ncol(coef_summary))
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

############################################################################################################################################
########################## merge with the suggestive SNPs from aim 1 association analysis ##################################################

list.files("./Imputation/plinkout/MIS", pattern = "covar_mds_c2.sig5x10e-4.PLINK", all.files = T)

aim1_snp_file_1 = "./Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumalphaCarotene.covar_mds_c2.sig5x10e-4.PLINK.txt"      
aim1_snp_file_2 = "./Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_serumcarotenoid.covar_mds_c2.sig5x10e-4.PLINK.txt"         
aim1_snp_file_3 = "./Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumcryptoxanthin.covar_mds_c2.sig5x10e-4.PLINK.txt"      
aim1_snp_file_4 = "./Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumlutein_zeaxanthin.covar_mds_c2.sig5x10e-4.PLINK.txt"  
aim1_snp_file_5 = "./Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_beta_Carotene.covar_mds_c2.sig5x10e-4.PLINK.txt"
aim1_snp_file_6 = "./Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_Lycopene.covar_mds_c2.sig5x10e-4.PLINK.txt"     
aim1_snp_file_7 = "./Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar_mds_c2.sig5x10e-4.PLINK.txt" 

aim1_snp_1 = read.table(aim1_snp_file_1, header = T)

output_1 = "./Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_high.txt"
output_2 = "./Imputation_aim2/coefficients_summary_log2_Total_serumCarotenoid_6_0_high.txt"
output_3 = "./Imputation_aim2/coefficients_summary_log2_beta_Cryptoxanthin_6_0_high.txt"
output_4 = "./Imputation_aim2/coefficients_summary_log2_Serumlutein_zeaxanthin_6_0_high.txt"
output_5 = "./Imputation_aim2/coefficients_summary_log2_Total_beta_Carotene_6_0_high.txt"
output_6 = "./Imputation_aim2/coefficients_summary_log2_Total_Lycopene_6_0_high.txt"
output_7 = "./Imputation_aim2/coefficients_summary_dc2_avg_vm_6_0_high.txt"

aim2_snp_1 = read.table(output_1, header = T)

aim2_aim1_1 = merge(aim2_snp_1, aim1_snp_1, by = "SNP", all.x = TRUE)

output_aim2_aim1_1 = "./Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_high.covar_mds_c2.sig5x10e-4.PLINK.txt"
output_aim2_aim1_2 = "./Imputation_aim2/coefficients_summary_log2_Total_serumCarotenoid_6_0_high.covar_mds_c2.sig5x10e-4.PLINK.txt"
output_aim2_aim1_3 = "./Imputation_aim2/coefficients_summary_log2_beta_Cryptoxanthin_6_0_high.covar_mds_c2.sig5x10e-4.PLINK.txt"
output_aim2_aim1_4 = "./Imputation_aim2/coefficients_summary_log2_Serumlutein_zeaxanthin_6_0_high.covar_mds_c2.sig5x10e-4.PLINK.txt"
output_aim2_aim1_5 = "./Imputation_aim2/coefficients_summary_log2_Total_beta_Carotene_6_0_high.covar_mds_c2.sig5x10e-4.PLINK.txt"
output_aim2_aim1_6 = "./Imputation_aim2/coefficients_summary_log2_Total_Lycopene_6_0_high.covar_mds_c2.sig5x10e-4.PLINK.txt"
output_aim2_aim1_7 = "./Imputation_aim2/coefficients_summary_dc2_avg_vm_6_0_high.covar_mds_c2.sig5x10e-4.PLINK.txt"

for (i in 2:7) {
  aim1_snp = read.table(get(paste0("aim1_snp_file_", i)), header = T)
  aim2_snp = read.table(get(paste0("output_", i)), header = T)
  aim2_aim1_snp = merge(aim2_snp, aim1_snp, by = "SNP", all.x = TRUE)
  write.table(aim2_aim1_snp, file = get(paste0("output_aim2_aim1_", i)), sep = "\t", quote = F, row.names = F)
}

###################################################################################
##################### select the ID with SNPs for meta-analysis ###################
output_1 = "./Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_high.txt"
output_2 = "./Imputation_aim2/coefficients_summary_log2_Total_serumCarotenoid_6_0_high.txt"
output_3 = "./Imputation_aim2/coefficients_summary_log2_beta_Cryptoxanthin_6_0_high.txt"
output_4 = "./Imputation_aim2/coefficients_summary_log2_Serumlutein_zeaxanthin_6_0_high.txt"
output_5 = "./Imputation_aim2/coefficients_summary_log2_Total_beta_Carotene_6_0_high.txt"
output_6 = "./Imputation_aim2/coefficients_summary_log2_Total_Lycopene_6_0_high.txt"
output_7 = "./Imputation_aim2/coefficients_summary_dc2_avg_vm_6_0_high.txt"

# test in one file
aim2_snp_1 = read.table(output_1, header = T)
pattern = "^.*`1$"
aim2_snp_1[grepl(pattern, aim2_snp_1$ID), ]

output_selected_1 = "./Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_high_PLINK_SNP.txt"
output_selected_2 = "./Imputation_aim2/coefficients_summary_log2_Total_serumCarotenoid_6_0_high_PLINK_SNP.txt"
output_selected_3 = "./Imputation_aim2/coefficients_summary_log2_beta_Cryptoxanthin_6_0_high_PLINK_SNP.txt"
output_selected_4 = "./Imputation_aim2/coefficients_summary_log2_Serumlutein_zeaxanthin_6_0_high_PLINK_SNP.txt"
output_selected_5 = "./Imputation_aim2/coefficients_summary_log2_Total_beta_Carotene_6_0_high_PLINK_SNP.txt"
output_selected_6 = "./Imputation_aim2/coefficients_summary_log2_Total_Lycopene_6_0_high_PLINK_SNP.txt"
output_selected_7 = "./Imputation_aim2/coefficients_summary_dc2_avg_vm_6_0_high_PLINK_SNP.txt"

for (i in 1:7) {
  aim2_snp = read.table(get(paste0("output_", i)), header = T)
  aim2_snp_selected = aim2_snp[grepl(pattern, aim2_snp$ID), ]
  write.table(aim2_snp_selected, file = get(paste0("output_selected_", i)), sep = "\t", quote = F, row.names = F)
}
