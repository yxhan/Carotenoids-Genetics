## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# sinteractive --mem=100g --cpus-per-task=8 --time=24:00:00
# module load R
# R

##################################### select variants from variants features (subset) #################################
setwd(paste0(PROJECT_DIR, "/Imputation_aim2"))
workdir = getwd()

list.files("./plinkout/MIS/", pattern = "assoc.linear", all.files = T)

filedir = c("./plinkout/MIS/")
name = c("Merged_A2_MIS_Rsq03_SNPClean_SampleClean")
pheno = c("log2_SerumalphaCarotene",
          "log2_serumcarotenoid",
          "log2_Serumcryptoxanthin",
          "log2_Serumlutein_zeaxanthin",
          "log2_SerumTotal_beta_Carotene",
          "log2_SerumTotal_Lycopene",
          "skincarotenoid")
mod = c("covar_mds_c2")
assoc = c(".assoc.linear")

# write the data_add table and get the significant SNPs
for (i in pheno) {
  for (j in mod) {
    data.sig = data.frame()
    data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
    data$pheno = i
    data$cov = j
    
    data_add = data[grep("ADD", data$TEST),]
    #data.sig = data_add[(data_add$P < 5 * 10E-08),]
    #data.sig = data_add[(data_add$P < 5 * 10E-06),]
    data.sig = data_add[(data_add$P < 5 * 10E-07),]
    #data.sig = data_add[(data_add$P < 5 * 10E-04),]
  }

  write.table(data.sig, paste0(filedir, name, ".", i, ".", j, ".sig5x10e-7.PLINK.txt"), 
  sep = "\t", quote = F, row.names = F, col.names = T)
}
#########################################################################################################################################





##################################### select variants from variants features (subset) - for skincarotenoid ##############################
setwd(paste0(PROJECT_DIR, "/Imputation"))
workdir = getwd()

list.files("./plinkout/MIS_race/", pattern = "assoc.linear", all.files = T)

filedir = c("./plinkout/MIS_race/")
name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
pheno = c("skincarotenoid")
mod = c("covar2")
race = c("race_ethn1",
        "race_ethn2",
        "race_ethn3",
        "race_ethn4")

assoc = c(".assoc.linear")

# write the data_add table and get the significant SNPs
for (i in race) {
  for (j in mod) {
    data.sig = data.frame()
    data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
    data$pheno = pheno
    data$cov = j
    
    data_add = data[grep("ADD", data$TEST),]
    data_add = data_add[(data_add$P != "NA"),]
    data.sig = data_add[(data_add$P < 5 * 10E-08),]
  }

  write.table(data.sig, paste0(filedir, name, ".", pheno, ".", i, ".", j, ".sig5x10e-8.PLINK.txt"), 
  sep = "\t", quote = F, row.names = F, col.names = T)
}

########################################################################################################################################

##################################### select variants from variants features (subset) #################################
setwd(paste0(PROJECT_DIR, "/Imputation"))
workdir = getwd()

list.files("./plinkout/MIS/", pattern = "assoc.linear", all.files = T)

filedir = c("./plinkout/MIS/")
name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
pheno = c("skincarotenoid")
mod = c("covar2")
assoc = c(".assoc.linear")

# write the data_add table and get the significant SNPs
for (i in pheno) {
  for (j in mod) {
    data.sig = data.frame()
    data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
    data$pheno = i
    data$cov = j
    
    data_add = data[grep("ADD", data$TEST),]
    data.sig = data_add[(data_add$P < 5 * 10E-08),]
    #data.sig = data_add[(data_add$P < 5 * 10E-06),]
    #data.sig = data_add[(data_add$P < 5 * 10E-07),]
  }

  write.table(data.sig, paste0(filedir, name, ".", i, ".", j, ".sig5x10e-8.PLINK.txt"), 
  sep = "\t", quote = F, row.names = F, col.names = T)
}
###########################################################################################################################







###########################################################################################################################
##################################### select variants from variants features (subset) #################################
setwd(paste0(PROJECT_DIR, "/Imputation"))
workdir = getwd()

# PKD1L2 chr16 81100000 81300000
# BCO1  chr16 81260000  81350000
list.files("./plinkout/MIS/", pattern = "assoc.linear", all.files = T)
list.files("./plinkout/MIS/", pattern = "BCO1", all.files = T)

filedir = c("./plinkout/MIS/")
name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
#pheno = c("log2_SerumalphaCarotene",
#          "log2_serumcarotenoid",
#          "log2_Serumcryptoxanthin",
#          "log2_Serumlutein_zeaxanthin",
#          "log2_SerumTotal_beta_Carotene",
#          "log2_SerumTotal_Lycopene",
#          "skincarotenoid")
pheno = c("log2_SerumTotal_beta_Carotene")
mod = c("covar_mds_c2")

assoc = c(".assoc.linear")

# write the data_add table and get the significant SNPs
for (i in pheno) {
  for (j in mod) {
    data.s = data.frame()
    data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
    data$pheno = i
    data$cov = j
    
    data_add = data[grep("ADD", data$TEST),]
    data_add$CHR = as.numeric(data_add$CHR)
    data_add$BP = as.numeric(data_add$BP)
    data.s = data_add[(data_add$CHR = 16 & data_add$BP > 81100000 & data_add$BP < 81350000),]
  }

  write.table(data.s, paste0(filedir, name, ".", i, ".", j, ".PKD1L2_BCO1_PLINK.txt"), 
  sep = "\t", quote = F, row.names = F, col.names = T)
}
#########################################################################################################################################





















##################################### select variants with know information ######################################

# select variants got from the genotype association result from the imputed datasets
# Variants are curated from CarotenoidsGWAS_SNPClean_SampleClean.sig.gif.xlsx, sheet "CarotenoidsGWAS_10E-8"
setwd(paste0(PROJECT_DIR, "/Imputation"))
workdir = getwd()

list.files("./plinkout/MIS/", pattern = "assoc.linear", all.files = T)

filedir = c("./plinkout/MIS/")
name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
pheno = c("log2_SerumalphaCarotene",
          "log2_serumcarotenoid",
          "log2_Serumcryptoxanthin",
          "log2_Serumlutein_zeaxanthin",
          "log2_SerumTotal_beta_Carotene",
          "log2_SerumTotal_Lycopene",
          "skincarotenoid")
assoc = c(".assoc.linear")
mod = c("covar2",
        "covar",
        "covar_mds",
        "covar_mds_c1",
        "covar_mds_c2",
        "snps")
var = read.table("CarotenoidsGWAS10E-8_MIS.txt", header = T)

# write the data_add table and get the significant SNPs
for (i in pheno) {
  data.sig.pheno = data.frame()
  for (j in mod) {
    data.sig = data.frame()
    data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
    data$pheno = i
    data$cov = j
    
    data_add = data[grep("ADD", data$TEST),]

    for (s in var$ID) {
      data.s = data_add[grep(s, data_add$SNP),]
      data.sig = rbind(data.sig, data.s)
    }
    data.sig.pheno = rbind(data.sig.pheno, data.sig)
  }
  write.table(data.sig.pheno, paste0(filedir, name, ".", i, ".PLINK.genotyped.txt"), 
                sep = "\t", quote = F, row.names = F, col.names = T)
}
