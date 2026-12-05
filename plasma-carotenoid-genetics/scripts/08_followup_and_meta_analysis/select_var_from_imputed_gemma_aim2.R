## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# sinteractive --mem=80g --cpus-per-task=8 --time=24:00:00
# module load R
# R

##################################### select variants from variants features (subset) #################################
setwd(paste0(PROJECT_DIR, "/Imputation_aim2"))
workdir = getwd()

list.files("./output/", pattern = "covar2.lmm.assoc.txt", all.files = T)

filedir = c("./output/")
name = c("Merged_A2_MIS_Rsq03_SNPClean_SampleClean")
pheno = c("log2_SerumalphaCarotene",
          "log2_serumcarotenoid",
          "log2_Serumcryptoxanthin",
          "log2_Serumlutein_zeaxanthin",
          "log2_SerumTotal_beta_Carotene",
          "log2_SerumTotal_Lycopene",
          "skincarotenoid")
mod = c("covar2")

assoc = c(".lmm.assoc.txt")

# write the data_add table and get the significant SNPs
for (i in pheno) {
  for (j in mod) {
    data.sig = data.frame()
    data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
    data$pheno = i
    data$cov = j

    #data.sig = data[(data$p_wald < 5 * 10E-08 | data$p_lrt < 5 * 10E-08 | data$p_score < 5 * 10E-08),]
    #data.sig = data[(data$p_wald < 5 * 10E-06 | data$p_lrt < 5 * 10E-06 | data$p_score < 5 * 10E-06),]
    data.sig = data[(data$p_wald < 5 * 10E-07 | data$p_lrt < 5 * 10E-07 | data$p_score < 5 * 10E-07),]
    #data.sig = data[(data$p_wald < 5 * 10E-04 | data$p_lrt < 5 * 10E-04 | data$p_score < 5 * 10E-04),]
  }

  #write.table(data.sig, paste0(filedir, name, ".", i, ".", j, ".sig5x10e-8.GEMMA.txt"), 
  #write.table(data.sig, paste0(filedir, name, ".", i, ".", j, ".sig5x10e-6.GEMMA.txt"), 
  write.table(data.sig, paste0(filedir, name, ".", i, ".", j, ".sig5x10e-7.GEMMA.txt"),
  #write.table(data.sig, paste0(filedir, name, ".", i, ".", j, ".sig5x10e-4.GEMMA.txt"), 
  sep = "\t", quote = F, row.names = F, col.names = T)
}


cat output/*sig5x10e-7* > output/Merged_A2_MIS_Rsq03_SNPClean_SampleClean.covar2.sig5x10e-7.GEMMA.txt
cat output/*sig5x10e-8* > output/Merged_A2_MIS_Rsq03_SNPClean_SampleClean.covar2.sig5x10e-8.GEMMA.txt
cat output/*sig5x10e-6* > output/Merged_A2_MIS_Rsq03_SNPClean_SampleClean.covar2.sig5x10e-6.GEMMA.txt

##################################### select variants from variants features (subset) - for skincarotenoid ##############################
setwd(paste0(PROJECT_DIR, "/Imputation"))
workdir = getwd()

list.files("./output/", pattern = ".covar2.lmm.assoc.txt", all.files = T)

filedir = c("./output/")
name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
pheno = c("skincarotenoid")
mod = c("covar_mds_c2")
race = c("race_ethn1",
        "race_ethn2",
        "race_ethn3",
        "race_ethn4")

assoc = c(".lmm.assoc.txt")

# write the data_add table and get the significant SNPs
for (i in race) {
  for (j in mod) {
    data.sig = data.frame()
    data = read.table(paste0(filedir, name, ".", pheno, ".", i, ".", j, assoc), header = T)
    data$pheno = pheno
    data$cov = j
    data$race = i
    
    data.sig = data[(data$p_wald < 5 * 10E-08 | data$p_lrt < 5 * 10E-08 | data$p_score < 5 * 10E-08),]
  }

  write.table(data.sig, paste0(filedir, name, ".", pheno, ".", i, ".", j, ".sig5x10e-8.GEMMA.txt"), 
  sep = "\t", quote = F, row.names = F, col.names = T)
}












##################################### select variants with know information ######################################
# select variants got from the genotype association result from the imputed datasets
# Variants are curated from CarotenoidsGWAS_SNPClean_SampleClean.sig.gif.xlsx, sheet "CarotenoidsGWAS_10E-8"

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
