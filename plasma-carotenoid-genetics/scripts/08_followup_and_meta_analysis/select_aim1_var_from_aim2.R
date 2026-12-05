## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# sinteractive --mem=100g --cpus-per-task=8 --time=24:00:00
# module load R
# R

setwd(paste0(PROJECT_DIR, "/Imputation_aim2/plinkout"))
workdir = getwd()

list.files("./MIS/", pattern = "assoc.linear", all.files = T)

# select variants got from the genotype association result from the imputed datasets
# Variants are curated from CarotenoidsGWAS_SNPClean_SampleClean.sig.gif.xlsx, sheet "CarotenoidsGWAS_10E-8"

filedir = c("./MIS/")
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

snp_aim1 = paste0(PROJECT_DIR, "/Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.covar_mds_c2.sig5x10e-6.PLINK.txt")

var = read.table(snp_aim1, header = T)

# write the data_add table and get the significant SNPs
for (i in pheno) {
  data.sig.pheno = data.frame()
  for (j in mod) {
    data.sig = data.frame()
    data = read.table(paste0(filedir, name, ".", i, ".", j, assoc), header = T)
    data$pheno = i
    data$cov = j
    
    data_add = data[grep("ADD", data$TEST),]

    for (s in var$SNP) {
      data.s = data_add[grep(s, data_add$SNP),]
      data.sig = rbind(data.sig, data.s)
    }
    data.sig.pheno = rbind(data.sig.pheno, data.sig)
  }
  write.table(data.sig.pheno, paste0(filedir, name, ".", i, ".PLINK.aim1_aim2.txt"), 
                sep = "\t", quote = F, row.names = F, col.names = T)
}
