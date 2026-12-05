## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# sinteractive --mem=80g --cpus-per-task=8 --time=24:00:00
# module load R
# R

# Merge meta-analysis files and PLINK association study results
setwd(paste0(PROJECT_DIR, "/MetaAnalysis"))
workdir = getwd()

list.files("./aim1_aim2Only_1/", pattern = "*_1.tbl", all.files = T)

filedir = c("./aim1_aim2Only_1/")
name = c("MetaAnalysis_MIS_PLINK_covar_mds_c2_aim1_aim2Only")
pheno = c("log2_SerumalphaCarotene",
          "log2_serumcarotenoid",
          "log2_Serumcryptoxanthin",
          "log2_Serumlutein_zeaxanthin",
          "log2_SerumTotal_beta_Carotene",
          "log2_SerumTotal_Lycopene",
          "skincarotenoid")
assoc = c("_1.tbl")

filedir.1 = c(paste0(PROJECT_DIR, "/Imputation/plinkout/MIS/"))
name.1 = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
assoc.1 = c("covar_mds_c2.assoc.linear.add")

filedir.2 = c(paste0(PROJECT_DIR, "/Imputation_aim2/plinkout/MIS/"))
name.2 = c("Merged_A2_MIS_Rsq03_SNPClean_SampleClean")
assoc.2 = c("covar_mds_c2.assoc.linear.add")

# write the data_add table and get the significant SNPs
for (i in pheno) {
      data.merged = data.frame()
      data = read.table(paste0(filedir, name, "_", i, assoc), header = T, sep = "\t", fill = T)
      names(data) = c("SNP", "Allele1", "Allele2", "Weight", "Zscore",  "P-value", "Direction")
      data$pheno = i
      data.1 = read.table(paste0(filedir.1, name.1, ".", i, ".", assoc.1), header = T)
      data.1 = data.1[, c("SNP", "CHR", "BP", "BETA", "P")]
      data.2 = read.table(paste0(filedir.2, name.2, ".", i, ".", assoc.2), header = T)
      data.2 = data.2[, c("SNP", "CHR", "BP", "BETA", "P")]
      data.merged = merge(merge(data, data.1, by = "SNP", all = TRUE), data.2, by = "SNP", all = TRUE)
      write.table(data.merged, paste0(filedir, name, ".", i, ".merged12.txt"), 
      sep = "\t", quote = F, row.names = F, col.names = T)
}



# Merge meta-analysis files and GEMMA association study results
setwd(paste0(PROJECT_DIR, "/MetaAnalysis"))
workdir = getwd()

list.files("./aim1_aim2Only_1/", pattern = "*_1.tbl", all.files = T)

filedir = c("./aim1_aim2Only_1/")
name = c("MetaAnalysis_MIS_GEMMA_covar2_aim1_aim2Only")
pheno = c("log2_SerumalphaCarotene",
          "log2_serumcarotenoid",
          "log2_Serumcryptoxanthin",
          "log2_Serumlutein_zeaxanthin",
          "log2_SerumTotal_beta_Carotene",
          "log2_SerumTotal_Lycopene",
          "skincarotenoid")
assoc = c("_1.tbl")

filedir.1 = c(paste0(PROJECT_DIR, "/Imputation/output/"))
name.1 = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
assoc.1 = c("covar2.lmm.assoc.txt")

filedir.2 = c(paste0(PROJECT_DIR, "/Imputation_aim2/output/"))
name.2 = c("Merged_A2_MIS_Rsq03_SNPClean_SampleClean")
assoc.2 = c("covar2.lmm.assoc.txt")

# write the data_add table and get the significant SNPs
for (i in pheno) {
      data.merged = data.frame()
      data = read.table(paste0(filedir, name, "_", i, assoc), header = T, sep = "\t", fill = T)
      names(data) = c("rs", "Allele1", "Allele2", "Weight", "Zscore",  "P-value", "Direction")
      data$pheno = i
      data.1 = read.table(paste0(filedir.1, name.1, ".", i, ".", assoc.1), header = T)
      data.1 = data.1[, c("rs", "chr", "ps", "af", "beta", "p_wald", "p_lrt", "p_score")]
      data.2 = read.table(paste0(filedir.2, name.2, ".", i, ".", assoc.2), header = T)
      data.2 = data.2[, c("rs", "chr", "ps", "af", "beta", "p_wald", "p_lrt", "p_score")]
      data.merged = merge(merge(data, data.1, by = "rs", all = T), data.2, by = "rs", all = T)
      write.table(data.merged, paste0(filedir, name, ".", i, ".merged12.txt"), 
      sep = "\t", quote = F, row.names = F, col.names = T)
}


#####################################################################################################
# filter the *merged12.txt by meta-analysis P-value
setwd(paste0(PROJECT_DIR, "/MetaAnalysis"))
workdir = getwd()

list.files("./aim1_aim2Only_1/", pattern = "*merged12.txt", all.files = T)

file_names = list.files("./aim1_aim2Only_1/", pattern = "*merged12.txt", full.names = T)
for (file in file_names) {
  data = read.table(file, header = T)
  data_sorted = data[order(data[, 6]), ]
  data_filtered = data_sorted[data_sorted[, 6] <= 0.01, ]
  new_file = sub(".txt$", "_pval01.txt", file)
  write.table(data_filtered, new_file, sep = "\t", quote = F, row.names = F)
}
#####################################################################################################

#####################################################################################################
# filter the *merged12.txt by both meta-analysis P-value and aim1 p-val and aim2 p-val
setwd(paste0(PROJECT_DIR, "/MetaAnalysis"))
workdir = getwd()

list.files("./aim1_aim2Only_1/", pattern = "*merged12.txt", all.files = T)

#### Meta P.value <= 0.05
# GEMMA
file_names = list.files("./aim1_aim2Only_1", pattern = "GEMMA.*merged12\\.txt$", full.names = T)
for (file in file_names) {
  data = read.table(file, header = T)
  data_filtered = data[(data$P.value <= 0.05 & data$p_lrt.x <= 5e-7) | (data$P.value <= 0.05 & data$p_lrt.y <= 5e-7),]
  data_filtered_no_na = data_filtered[rowSums(is.na(data_filtered)) < ncol(data_filtered), ]
  new_file = sub(".txt$", "_pval01_5e-7.txt", file)
  write.table(data_filtered_no_na, new_file, sep = "\t", quote = F, row.names = F)
}

# PLINK
file_names = list.files("./aim1_aim2Only_1", pattern = "PLINK.*merged12\\.txt$", full.names = T)
for (file in file_names) {
  data = read.table(file, header = T)
  data_filtered = data[(data$P.value <= 0.05 & data$P.x <= 5e-7) | (data$P.value <= 0.05 & data$P.y <= 5e-7),]
  data_filtered_no_na = data_filtered[rowSums(is.na(data_filtered)) < ncol(data_filtered), ]
  new_file = sub(".txt$", "_pval01_5e-7.txt", file)
  write.table(data_filtered_no_na, new_file, sep = "\t", quote = F, row.names = F)
}


#### no limit for Meta P.value 
# GEMMA
file_names = list.files("./aim1_aim2Only_1", pattern = "GEMMA.*merged12\\.txt$", full.names = T)
for (file in file_names) {
  data = read.table(file, header = T)
  data_filtered = data[(data$p_lrt.x <= 5e-7 | data$p_lrt.y <= 5e-7),]
  data_filtered_no_na = data_filtered[rowSums(is.na(data_filtered)) < ncol(data_filtered), ]
  new_file = sub(".txt$", "_pval5e-7.txt", file)
  write.table(data_filtered_no_na, new_file, sep = "\t", quote = F, row.names = F)
}

# PLINK
file_names = list.files("./aim1_aim2Only_1", pattern = "PLINK.*merged12\\.txt$", full.names = T)
for (file in file_names) {
  data = read.table(file, header = T)
  data_filtered = data[(data$P.x <= 5e-7 | data$P.y <= 5e-7),]
  data_filtered_no_na = data_filtered[rowSums(is.na(data_filtered)) < ncol(data_filtered), ]
  new_file = sub(".txt$", "_pval5e-7.txt", file)
  write.table(data_filtered_no_na, new_file, sep = "\t", quote = F, row.names = F)
}
#####################################################################################################
