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

########### add columns for matching the phenotype/measurement with aim1 study
meta2.filled$Total_serumCarotenoid = meta2.filled[["trans-Lutein"]] + meta2.filled[["trans-Zeaxanthin"]] +  meta2.filled[["beta-Cryptoxanthin"]] + 
  meta2.filled[["Total Lycopene"]] + meta2.filled[["alpha-Carotene"]] +  meta2.filled[["Total beta-Carotene"]]

meta2.filled$Serumlutein_zeaxanthin = meta2.filled[["trans-Lutein"]] + meta2.filled[["trans-Zeaxanthin"]]

########### add columns for average Melanin and average Hemoglobin from the 3 measurements for each time point
meta2.filled$dc2_avg_mi = rowMeans(meta2.filled[, c("dc2_arm_mi1", "dc2_arm_mi2", "dc2_arm_mi3")])
meta2.filled$dc2_avg_hi = rowMeans(meta2.filled[, c("dc2_arm_hi1", "dc2_arm_hi2", "dc2_arm_hi3")])

##########################################################################################################################################################
##########################################################################################################################################################
# combine the food intake data from foodcarotenoids_aim2.xlsx to baseline data, and write the phenotype and covariate files for association study
fvaim2 = read_excel("./supporting_files/foodcarotenoids_aim2.xlsx")
fvaim2$screener2_pptid = paste0("PA", fvaim2$participantid)

dat2 = merge(meta2.filled[(meta2.filled$redcap_event_name == "baseline_study_vis_arm_1"),], fvaim2, by = "screener2_pptid")

# get the PCA component/cluster values
mds2 = read.table("./PLINK_output_aim2/CarotenoidsGWAS_A2_SNPClean_SampleClean_MDS.mds", header = T)

dat2 = merge(dat2, mds2[, c("FID", "IID", "C1", "C2", "C3")], by.x = "screener2_pptid", by.y = "IID", all.y = T)
dat2$IID = dat2$screener2_pptid
# log2 transpose
# names(dat2)
dat2$log2_Serumalpha_Carotene = log2(dat2[["alpha-Carotene"]])
dat2$log2_serumcarotenoid = log2(dat2$Total_serumCarotenoid)
dat2$log2_Serumcryptoxanthin = log2(dat2[["beta-Cryptoxanthin"]])
dat2$log2_Serumlutein_zeaxanthin = log2(dat2$Serumlutein_zeaxanthin)
dat2$log2_SerumTotal_beta_Carotene = log2(dat2[["Total beta-Carotene"]])
dat2$log2_SerumTotal_Lycopene = log2(dat2[["Total Lycopene"]])
dat2$skincarotenoid = log2(dat2$dc2_avg_vm)

dat2$log2_foodcarotenoid = log2(dat2$food_carotenoid)
dat2$log2_food_bcar = log2(dat2[["Beta_carotene__mcg_"]])
dat2$log2_food_acar = log2(dat2[["Alpha_carotene__mcg_"]])
dat2$log2_food_bcryp = log2(dat2[["Beta_cryptoxanthin__mcg_"]])
dat2$log2_food_lyco = log2(dat2[["Lycopene__mcg_"]])
dat2$log2_food_lut = log2(dat2[["Lutein___zeaxanthin__mcg_"]])

pheno = c("log2_serumcarotenoid",
          "log2_SerumTotal_beta_Carotene",
          "log2_Serumalpha_Carotene",
          "log2_Serumcryptoxanthin",
          "log2_SerumTotal_Lycopene",
          "log2_Serumlutein_zeaxanthin",
          "skincarotenoid")

covar = c("log2_foodcarotenoid",
          "log2_food_bcar",
          "log2_food_acar",
          "log2_food_bcryp",
          "log2_food_lyco",
          "log2_food_lut")

# get the aim2-only participants list by excluding IDs from aim1_in_aim2 list
aim1_in_aim2 = read_excel("./supporting_files/Aim 1 Participants in Aim 2.xlsx", sheet = "Aim 1 Participants in Aim 2")
aim1_in_aim2 = aim1_in_aim2[order(aim1_in_aim2$`Participant ID`),]
names(aim1_in_aim2)

# exclude participants of aim1_in_aim2 from aim2 list
dat2_aim2 = dat2 %>% filter(!participantid %in% aim1_in_aim2$`Participant ID`)
dat2_aim2 = dat2_aim2[order(dat2_aim2$FID),]
dim(dat2_aim2)

# write files as model testing input file - phenotype
write.table(dat2_aim2[, c("IID", "IID", "log2_serumcarotenoid")], 
            "./supporting_files/phenotype_Aim2only_log2_serumcarotenoid.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "skincarotenoid")], 
            "./supporting_files/phenotype_Aim2only_skincarotenoid.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "log2_Serumalpha_Carotene")], 
            "./supporting_files/phenotype_Aim2only_log2_SerumalphaCarotene.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "log2_SerumTotal_beta_Carotene")], 
            "./supporting_files/phenotype_Aim2only_log2_SerumTotal_beta_Carotene.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "log2_SerumTotal_Lycopene")], 
            "./supporting_files/phenotype_Aim2only_log2_SerumTotal_Lycopene.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "log2_Serumcryptoxanthin")], 
            "./supporting_files/phenotype_Aim2only_log2_Serumcryptoxanthin.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "log2_Serumlutein_zeaxanthin")], 
            "./supporting_files/phenotype_Aim2only_log2_Serumlutein_zeaxanthin.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)


# write files as covariates input file
# for model: Skin carotenoid score = 
# bmi + log2(food carotenoid) + race-ethn (depending on the model) + melanin index + hemoglobin index + [genetic variables]
write.table(dat2_aim2[, c("IID", "IID", "dc2_avg_bmi3", "log2_foodcarotenoid", "screener2_race", "dc2_avg_mi", "dc2_avg_hi")],
            "./supporting_files/covariates_Aim2only_log2_foodcarotenoid_forSkin.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "dc2_avg_bmi3", "log2_foodcarotenoid", "dc2_avg_mi", "dc2_avg_hi", "C1", "C2", "C3")],
            "./supporting_files/covariates_Aim2only_mds_log2_foodcarotenoid_forSkin.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "dc2_avg_bmi3", "log2_foodcarotenoid", "dc2_avg_mi", "dc2_avg_hi")],
            "./supporting_files/covariates_Aim2only_noRACE_log2_foodcarotenoid_forSkin.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

# carotenoid species
# covariates:     FID     IID	 AGE	SEX	    BMI	    screener2_race	foodcarotenoid
# covariates_mds: FID     IID     AGE    SEX     BMI     foodcarotenoid  C1      C2      C3
# covariates:     FID     IID	 AGE	SEX	    BMI	   log2_foodcarotenoid
names(dat2_aim2)
# log2_foodcarotenoid
write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "screener2_race", "log2_foodcarotenoid")],
            "./supporting_files/covariates_Aim2only_log2_foodcarotenoid.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "log2_foodcarotenoid", "C1", "C2", "C3")],
            "./supporting_files/covariates_Aim2only_mds_log2_foodcarotenoid.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "log2_foodcarotenoid")],
            "./supporting_files/covariates_Aim2only_noRACE_log2_foodcarotenoid.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

# food_bcar
write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "screener2_race", "log2_food_bcar")],
            "./supporting_files/covariates_Aim2only_log2_food_bcar.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "log2_food_bcar", "C1", "C2", "C3")],
            "./supporting_files/covariates_Aim2only_mds_log2_food_bcar.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "log2_food_bcar")],
            "./supporting_files/covariates_Aim2only_noRACE_log2_food_bcar.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)


# food_acar
write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "screener2_race", "log2_food_acar")],
            "./supporting_files/covariates_Aim2only_log2_food_acar.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "log2_food_acar", "C1", "C2", "C3")],
            "./supporting_files/covariates_Aim2only_mds_log2_food_acar.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "log2_food_acar")],
            "./supporting_files/covariates_Aim2only_noRACE_log2_food_acar.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)


# food_bcryp
write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "screener2_race", "log2_food_bcryp")],
            "./supporting_files/covariates_Aim2only_log2_food_bcryp.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "log2_food_bcryp", "C1", "C2", "C3")],
            "./supporting_files/covariates_Aim2only_mds_log2_food_bcryp.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "log2_food_bcryp")],
            "./supporting_files/covariates_Aim2only_noRACE_log2_food_bcryp.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)


# food_lyco
write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "screener2_race", "log2_food_lyco")],
            "./supporting_files/covariates_Aim2only_log2_food_lyco.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "log2_food_lyco", "C1", "C2", "C3")],
            "./supporting_files/covariates_Aim2only_mds_log2_food_lyco.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "log2_food_lyco")],
            "./supporting_files/covariates_Aim2only_noRACE_log2_food_lyco.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)


# food_lut
write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "screener2_race", "log2_food_lut")],
            "./supporting_files/covariates_Aim2only_log2_food_lut.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "log2_food_lut", "C1", "C2", "C3")],
            "./supporting_files/covariates_Aim2only_mds_log2_food_lut.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2_aim2[, c("IID", "IID", "screener2_age", "screener2_sex", "dc2_avg_bmi3", "log2_food_lut")],
            "./supporting_files/covariates_Aim2only_noRACE_log2_food_lut.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

