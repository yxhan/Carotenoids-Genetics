## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# sinteractive --mem=100g --cpus-per-task=8 --time=24:00:00
# module load R
# R

setwd(paste0(PROJECT_DIR, "/Imputation"))
workdir = getwd()

list.files("./plinkout/MIS_race/", all.files = T)

# select variants of interest (VOI) from the list of association result files
# VOI are curated from Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.PLINK.sig.txt 
# that are of p-value < 5E-8 from skincarotenoids, covar and covar2 sets

filedir = c("./plinkout/MIS_race/")
name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
pheno = c("skincarotenoid")
race = c("race_ethn1", "race_ethn2", "race_ethn3", "race_ethn4")
mod = c("covar2",
        "covar",
        "covar_mds",
        "covar_mds_c1",
        "covar_mds_c2",
        "snps")
assoc = c(".assoc.linear")

var = read.table("Merged_MIS_TOPMed_Rsq03_SNPClean_SampleClean_skincarotenoids_curated.txt", header = T)
# can not select PLINK variants from GEMMA results as all the 4 race_ethn groups return nothing

# write the data_add table and get the significant SNPs
for (i in race) {
  data.var = data.frame()
  for (j in mod) {
    data.sig = data.frame()
    data = read.table(paste0(filedir, name, ".", pheno, ".", i, ".", j, assoc), header = T)
    data$pheno = pheno
    data$race = i
    data$cov = j
    
    data_add = data[grep("ADD", data$TEST),]

    for (s in var$SNP) {
      data.s = data_add[grep(s, data_add$SNP),]
      data.sig = rbind(data.sig, data.s)
    }
    data.var = rbind(data.var, data.sig)
  }
  write.table(data.var, paste0(filedir, name, ".", pheno, ".", i, ".PLINK.var.curated.txt"), 
                sep = "\t", quote = F, row.names = F, col.names = T)
}


#######################################################################################################
# get the AF for the similar set of variants from the frq files that calculated by imputationServerAssociationAnalysis_PLINK_race_ethn_freq.sh
setwd(paste0(PROJECT_DIR, "/Imputation"))
workdir = getwd()

list.files("./plinkout/MIS_race/", pattern = "*frq", all.files = T)

filedir = c("./plinkout/MIS_race/")
name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
race = c("race_ethn1", "race_ethn2", "race_ethn3", "race_ethn4")
assoc = c(".freq.frq")

var = read.table("Merged_MIS_TOPMed_Rsq03_SNPClean_SampleClean_skincarotenoids_curated.txt", header = T)
# can not select PLINK variants from GEMMA results as all the 4 race_ethn groups return nothing

# write the data_add table and get the significant SNPs
for (i in race) {
  data.frq = data.frame()

  data.sig = data.frame()
  data = read.table(paste0(filedir, name, ".", i, assoc), header = T)

  for (s in var$SNP) {
    data.s = data[grep(s, data$SNP),]
    data.sig = rbind(data.sig, data.s)
  }
  data.frq = rbind(data.frq, data.sig)

write.table(data.frq, paste0(filedir, name, ".", i, ".PLINK.var.curated.frq.txt"), 
            sep = "\t", quote = F, row.names = F, col.names = T)
}

#######################################################################################################
# get the AF for the similar set of variants from the whole cohort frq files that calculated by imputationServerAssociationAnalysis_PLINK_race_ethn_freq.sh
setwd(paste0(PROJECT_DIR, "/Imputation"))
workdir = getwd()

list.files("./plinkout/MIS_race/", pattern = "*frq", all.files = T)

filedir = c("./plinkout/MIS_race/")
name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
assoc = c(".freq.frq")

var = read.table("Merged_MIS_TOPMed_Rsq03_SNPClean_SampleClean_skincarotenoids_curated.txt", header = T)
# can not select PLINK variants from GEMMA results as all the 4 race_ethn groups return nothing

# write the data_add table and get the significant SNPs
data.frq = data.frame()
data.sig = data.frame()
data = read.table(paste0(filedir, name, assoc), header = T)
for (s in var$SNP) {
  data.s = data[grep(s, data$SNP),]
  data.sig = rbind(data.sig, data.s)
}
data.frq = rbind(data.frq, data.sig)
write.table(data.frq, paste0(filedir, name, ".PLINK.var.curated.frq.txt"), 
            sep = "\t", quote = F, row.names = F, col.names = T)




##################################### updated in June 2026 ##################################################################
# get the AF for the similar set of variants from the frq files that calculated by imputationServerAssociationAnalysis_PLINK_race_ethn_freq.sh
setwd(paste0(PROJECT_DIR, "/Imputation"))
workdir = getwd()

list.files("./plinkout/MIS_race/", pattern = "*frq", all.files = T)

filedir = c("./plinkout/MIS_race/")
name = c("Merged_MIS_Rsq03_SNPClean_SampleClean")
race = c("race_ethn1", "race_ethn2", "race_ethn3", "race_ethn4")
assoc = c(".freq.frq")

# var = read.table("Merged_MIS_TOPMed_Rsq03_SNPClean_SampleClean_skincarotenoids_curated.txt", header = T)
# updated in June 2026 use this file from $CAROT_WORKDIR/SNPnexus/skin_covar2_inflated/
var = read.table(paste0(PROJECT_DIR, "/Imputation/Merged_MIS_TOPMed_Rsq03_SNPClean_SampleClean_skincarotenoids_PLINK_covar2_inflated_1e-7.txt"), header = T)

# write the data_add table and get the significant SNPs
for (i in race) {
  data.frq = data.frame()

  data.sig = data.frame()
  data = read.table(paste0(filedir, name, ".", i, assoc), header = T)

  for (s in var$SNP) {
    data.s = data[grep(s, data$SNP),]
    data.sig = rbind(data.sig, data.s)
  }
  data.frq = rbind(data.frq, data.sig)

write.table(data.frq, paste0(filedir, name, ".", i, ".skincarotenoids_PLINK_covar2_inflated_1e-7.txt"), 
            sep = "\t", quote = F, row.names = F, col.names = T)
}



# run on Biowulf in background
# [shell command, not R] nohup Rscript $PROJECT_DIR/scripts/select_var_from_assoc_v2.R > output.log 2>&1 &

#
