## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
setwd(file.path(CAROT_WORKDIR, "Imputation"))
workdir = getwd()

list.files("./output", all.files = T)

library(stringr)
library(ggplot2)

dir = c("./output/")
server = c("MIS", "TOPMed")
filenames = list.files(paste0(dir, server), pattern = "gz", all.files = T)

dat = read.table(gzfile(paste0(dir, "/MIS/", "chr21.info.gz")), header = T, as.is = T) 
dat$chr = unlist(strsplit(dat$SNP, ":"))[1]

names(dat)
table(dat$Genotyped)
hist(as.numeric(dat$Rsq))
hist(as.numeric(dat$MAF))
ggplot(dat, aes(MAF,Rsq)) +
  geom_point()









###################################### analysis the combined file on biowulf
getwd()
# [1] "<HPC_USER_DIR>/NMGTH3A/Imputation/output"
list.files(".", all.files = T)

## MIS
info.mis = read.delim("MIS.info.gz", header = T, as.is = T)
info.mis$chr = sapply(strsplit(info.mis$SNP, ":"), `[`, 1)

info.mis.01 = info.mis[(info.mis$MAF <= 0.01),]
write.table(info.mis.01, "MIS.info.01.txt", sep = "\t", quote = F, row.names = F, col.names = T)

dim(info.mis.01)

info.mis.05 = info.mis[(info.mis$MAF > 0.01 & info.mis$MAF <= 0.05),]
write.table(info.mis.05, "MIS.info.05.txt", sep = "\t", quote = F, row.names = F, col.names = T)

dim(info.mis.05)

info.mis.05 = info.mis[(info.mis$MAF > 0.05),]
write.table(info.mis.05, "MIS.info.common.txt", sep = "\t", quote = F, row.names = F, col.names = T)

dim(info.mis.05)

## TOPMed
info.top = read.delim("TOPMed.info.gz", header = T, as.is = T)
info.top$chr = sapply(strsplit(info.top$SNP, ":"), `[`, 1)

info.top.01 = info.top[(info.top$MAF <= 0.01),]
write.table(info.top.01, "TOPMed.info.01.txt", sep = "\t", quote = F, row.names = F, col.names = T)

dim(info.top.01)

info.top.05 = info.top[(info.top$MAF > 0.01 & info.top$MAF <= 0.05),]
write.table(info.top.05, "TOPMed.info.05.txt", sep = "\t", quote = F, row.names = F, col.names = T)

dim(info.top.05)

info.top.05 = info.top[(info.top$MAF > 0.05),]
write.table(info.top.05, "TOPMed.info.common.txt", sep = "\t", quote = F, row.names = F, col.names = T)

dim(info.top.05)
