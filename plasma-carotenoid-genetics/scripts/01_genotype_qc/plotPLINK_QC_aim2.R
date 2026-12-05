## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# this is the script for plotting GWAS QC results

setwd(CAROT_WORKDIR)
workdir = getwd()

list.files("./PLINK_output_aim2", all.files = T)

library(ggplot2)
library(readxl)

################################ check basic stats #############################

miss = read.table("./PLINK_output_aim2/RAW_DATA_A2_missstat.lmiss", sep = "", header = T)
head(miss)

# Allele frequency statistics
frq = read.table("./PLINK_output_aim2/RAW_DATA_A2_mafstat.frq", sep = "", header = T)
head(frq)
maf.0 = frq[(frq$MAF == 0),]    #257413
maf.01 = frq[(frq$MAF <= 0.01),]#431723
maf.05 = frq[(frq$MAF <= 0.05),]#858304

ggplot(frq, aes(MAF)) +
  geom_histogram(bins = 100, color = "black", fill = "grey") +
  geom_vline(xintercept = 0.05, linetype = "dashed", color = "blue") +
  geom_vline(xintercept = 0.01, linetype = "dashed", color = "blue") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  xlab("MAF") +
  ylab("RAW DATA A2 Count") +
  ggtitle("MAF Distribution for aim2 data")

ggsave("./plots/aim2/maf_Distribution_rawdata_aim2.png")

#Hardy-Weinberg Equilibrium (HWE) test statistics
hwe = read.table("./PLINK_output_aim2/RAW_DATA_A2_hwestat.hwe", sep = "", header = T)
head(hwe)
hwe.00001=hwe[(hwe$P < 0.00001),] #40029
hwe.001=hwe[(hwe$P < 0.001),] #87718

ggplot(hwe, aes(P)) +
  geom_histogram(bins = 100, color = "black", fill = "grey") +
  geom_vline(xintercept = 0.00001, linetype = "dashed", color = "blue") +
  geom_vline(xintercept = 0.001, linetype = "dashed", color = "blue") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  xlab("MAF") +
  ylab("RAW DATA A2 Count") +
  ggtitle("HWE P-Value Distribution for aim2 data")

ggsave("./plots/aim2/hwe_Distribution_rawdata_aim2.png")

################################# Heterozygosity ###############################
het = read.table("./PLINK_output_aim2/CarotenoidsGWAS_A2.het", sep = "", header = T)
head(het)
names(het)
dim(het)

table(het$F)

# plot Heterozygosity F inbreeding coefficient estimate count/frequency
ggplot(het, aes(F, color = FID)) +
  geom_histogram(bins = 20, color = "black", fill = "grey") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  xlab("F inbreeding coefficient estimate") +
  ylab("Count") +
  ggtitle("Heterozygosity")

ggsave("./plots/aim2/heterozygosity_aim2.png")


################################### Relatedness ################################
relat = read.table("./PLINK_output_aim2/CarotenoidsGWAS_A2_genome.genome", sep = "", header = T)
head(relat)
names(relat)
dim(relat)

relat$pairIndex = seq.int(nrow(relat))

ggplot(relat, aes(pairIndex, PI_HAT)) +
  geom_bar(stat = "identity", width = 2.5) +
  geom_hline(yintercept = 0.1, linetype = "dashed") +
  geom_hline(yintercept = 0.2, linetype = "dashed") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  xlab("Observation Index Pairwise Comparisions") +
  ylab("PI_HAT") +
  ggtitle("Identity by Descent for aim2 data")

ggsave("./plots/aim2/relatedness_aim2.png")


relat0 = relat[(relat$PI_HAT > 0.9),]
nrow(relat0)

relat1 = relat[(relat$PI_HAT > 0.45 & relat$PI_HAT < 0.9),]
nrow(relat1)

relat2 = relat[(relat$PI_HAT > 0.12 & relat$PI_HAT < 0.25),]
nrow(relat2)

############################# Genome Studio Sample Table #######################
## Sex check from report, Genome Studio and PLINK
#samp = read.table("./GenomeStudio_output/SamplesTable.txt", sep = "\t", header = T)
samp = read_excel("./GenomeStudio_output/SamplesTable_aim2.xlsx")
names(samp)
dim(samp)
colnames(samp)[2] = c("Sample.ID")

#meta = read.csv("./supporting_files/Aim1datafile_10_1_2021.csv")
meta = read.csv("./supporting_files/VeggieMeterAim2_Data-10.10.2022.csv")
names(meta)
dim(meta)
meta$Sample.ID = paste0("PA", meta$screener2_pptid)
meta = na.omit(meta)

plink.sex = read.delim("./PLINK_output_aim2/CarotenoidsGWAS_A2_SexCheck.sexcheck", 
                       sep = "", header = T)
names(plink.sex)
dim(plink.sex)
names(plink.sex) = c("FID", "Sample.ID", "PEDSEX", "SNPSEX", "STATUS", "F"  )

samp.m = merge(samp, meta[, c("Sample.ID", "screener2_sex")], by = "Sample.ID", all = T)
dim(samp.m)

samp.mp = merge(samp.m, plink.sex[, c("Sample.ID", "SNPSEX")],  by = "Sample.ID", all = T)
names(samp.mp)
df.sex = samp.mp[, c("Sample.ID", "screener2_sex", "SNPSEX")]

write.table(df.sex, "./PLINK_output_aim2/CarotenoidsGWAS_A2_SexCheck_meta_GS_PLINK.txt", 
            sep = "\t", quote = F, row.names = F, col.names = T)

####################### Population stratification detection ####################
############################# ancestry cluster ##################################
clus = read.table("./PLINK_output_aim2/CarotenoidsGWAS_A2_SNPClean_SampleClean_MDS.mds", sep = "", header = T)
head(clus)
names(clus) = c("FID", "Sample.ID", "SOL", "C1", "C2", "C3", "C4", "C5", "C6")

clus.r = merge(clus, meta[, c("Sample.ID", "screener2_race")], by = "Sample.ID", all.x = T)

library(ggrepel)

ggplot(clus.r, aes(C1, C2, color = screener2_race)) +
  geom_point(shape = 16, size = 4, alpha = 0.5) +
  geom_point(data = clus.r[clus.r$Sample.ID == "PA1104",], color = "red", shape = 20, size = 4) +
  geom_point(data = clus.r[clus.r$Sample.ID == "PA2090",], color = "blue", shape = 20, size = 4) +
  geom_text_repel(aes(label = Sample.ID), data = ~ subset(., Sample.ID == "PA1104"), size = 6, color = "red", box.padding = 1, nudge_x = 0.05, nudge_y = 0.01) +
  geom_text_repel(aes(label = Sample.ID), data = ~ subset(., Sample.ID == "PA2090"), size = 6, color = "blue", box.padding = 1, nudge_x = 0.05, nudge_y = -0.01) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  scale_color_viridis_c(name = "Race-ethnicity") +
  xlab("PC1") +
  ylab("PC2") +
  ggtitle("PCA for Ancestry Cluster - Aim2")

ggsave("./plots/vaim2/pca_label_aim2.png")


####################### ancestry cluster against 1000Genomes data ##############
############################################################################################################################
################# ancestry analysis: prune (parameters adjusted) the merged study data and 1000Genome data #################
############################################################################################################################

# merged and pruned data (mpmds)
# mpmds2 = read.table("./PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean.all_phase3.matched.merge3.LD_100_20_03.pruned.mds", 
#                    sep = "", header = T)
# mpmds2 = read.table("./PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean.all_phase3.matched.merge3.LD_200_50_05.pruned.mds", 
#                    sep = "", header = T)
# mpmds2 = read.table("./PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean.all_phase3.matched.merge3.LD_500_100_05.pruned.mds", 
#                     sep = "", header = T)
# mpmds2 = read.table("./PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean.all_phase3.matched.merge3.LD_250_100_06.pruned.mds", 
#                     sep = "", header = T)
# mpmds2 = read.table("./PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean.all_phase3.matched.merge3.LD_250_100_075.pruned.mds", 
#                     sep = "", header = T)
# mpmds2 = read.table("./PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean.all_phase3.matched.merge3.LD_300_150_09.pruned.mds", 
#                     sep = "", header = T)
mpmds2 = read.table("./PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean.all_phase3.matched.merge3.mds", 
                    sep = "", header = T)
head(mpmds2)
dim(mpmds2)

# get the race_ethn info for the CarotenoidsGWAS samples
meta = read.csv("./supporting_files/Aim1datafile_10_1_2021.csv")
names(meta)
dim(meta)
meta$Sample.ID = paste0("PA", meta$participant_id)

names(mpmds2) = c("FID", "Sample.ID", "SOL", "C1", "C2", "C3", "C4", "C5", "C6")
mpmds2.r = merge(mpmds2, meta[, c("Sample.ID", "sex_screening", "race_ethn")], 
                 by = "Sample.ID", all.x = T)
head(mpmds2.r)
names(mpmds2.r) = c("IID", "FID", "SOL", "C1", "C2", "C3", "C4", "C5", "C6", "SEX", "SuperPop")

# 1000Genomes sample information
psam = read.table("./supporting_files/all_phase3.psam", sep = "", header = T)
head(psam)
table(psam$SuperPop)
table(psam$Population)

# get the race_ethn info for the 1000Genomes samples
mpmds2.pop = merge(mpmds2.r, psam[, c("IID", "SEX", "SuperPop", "Population")], 
                   by = "IID", all = T)
head(mpmds2.pop)
dim(mpmds2.pop)

# edit the race information information for the study data
# 1 = 'Non-Hispanic Black or African American'
# 2 = 'Asian'
# 3 = 'Non-Hispanic White or Caucasian'
# 4 = 'Hispanic'
# 5 = 'Other'
# 6 = 'Refused to answer'
mpmds2.pop.study = mpmds2.pop[grep("PA", mpmds2.pop$IID),]
dim(mpmds2.pop.study)
head(mpmds2.pop.study)
mpmds2.pop.study$SEX.y = mpmds2.pop.study$SEX.x
mpmds2.pop.study$SuperPop.y = mpmds2.pop.study$SuperPop.x
mpmds2.pop.study$Population = mpmds2.pop.study$SuperPop.x
mpmds2.pop.study[(mpmds2.pop.study$SuperPop.y == "1"),]$SuperPop.y = c("1-AfricanAmerican")
mpmds2.pop.study[(mpmds2.pop.study$SuperPop.y == "2"),]$SuperPop.y = c("2-Asian")
mpmds2.pop.study[(mpmds2.pop.study$SuperPop.y == "3"),]$SuperPop.y = c("3-Caucasian")
mpmds2.pop.study[(mpmds2.pop.study$SuperPop.y == "4"),]$SuperPop.y = c("4-Hispanic")

# merge back with the 1KG data
mpmds2.pop = rbind(mpmds2.pop.study, mpmds2.pop[!grepl("PA", mpmds2.pop$IID),])
names(mpmds2.pop) = c("IID", "FID", "SOL", "C1", "C2", "C3", "C4", "C5", "C6", "SEX.x", "SuperPop.x", "SEX", "SuperPop", "Population")
head(mpmds2.pop)
dim(mpmds2.pop)

mpmds2.pop$SuperPop = as.factor(mpmds2.pop$SuperPop)

library(ggplot2)

#### plot merged data - grey 1000Genome data
ggplot(mpmds2.pop, aes(C1, C2, color = SuperPop)) +
  #geom_point(shape = mpmds2.pop$SuperPop, size = 2, alpha = 0.5) +
  geom_point(shape = 5, size = 3, alpha = 1) +
  geom_point(data = mpmds2.pop[grep("PA", mpmds2.pop$IID),], shape = 17, size = 4, alpha = 1) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  scale_colour_manual(values = c("AFR" = "grey", "1-AfricanAmerican" = "blue1", 
                                 "AMR" = "grey", "2-Asian" = "green2", 
                                 "3-Caucasian" = "red3","EAS" = "grey", 
                                 "EUR" = "grey",
                                 "4-Hispanic" = "coral4",  "SAS" = "grey"),
                      breaks = c("AFR", "1-AfricanAmerican", "AMR", "2-Asian", "3-Caucasian",
                                 "EAS", "EUR", "4-Hispanic", "SAS"),
                      labels = c("African", "1-Non-Hispanic Black or African American", "Ad Mixed American", "2-Asian",
                                 "3-Non-Hispanic White or Caucasian", "East Asian", "European", "4-Hispanic", "South Asian"),
                      name = "Race-Ethnicity Group") +
  xlab("PC1") +
  ylab("PC2") +
  ggtitle("PCA for Ancestry Estimation")

ggsave("./plots/v4/ancestry_pca_merge3_grey_1KG_shape.png")

#### plot merged data
ggplot(mpmds2.pop, aes(C1, C2, color = SuperPop)) +
  #geom_point(shape = mpmds2.pop$SuperPop, size = 2, alpha = 0.5) +
  geom_point(shape = 2, size = 3, alpha = 0.75) +
  geom_point(data = mpmds2.pop[grep("PA", mpmds2.pop$IID),], shape = 17, size = 3, alpha = 0.75) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  scale_colour_manual(values = c("AFR" = "deeppink1", "1-AfricanAmerican" = "grey1", 
                                 "AMR" = "orange", "2-Asian" = "green2", 
                                 "3-Caucasian" = "red3","EAS" = "deepskyblue1", 
                                 "EUR" = "darkorchid3",
                                 "4-Hispanic" = "coral4",  "SAS" = "deepskyblue4"),
                      breaks = c("AFR", "1-AfricanAmerican", "AMR", "2-Asian", "3-Caucasian",
                                 "EAS", "EUR", "4-Hispanic", "SAS"),
                      labels = c("African", "1-Non-Hispanic Black or African American", "Ad Mixed American", "2-Asian",
                                 "3-Non-Hispanic White or Caucasian", "East Asian", "European", "4-Hispanic", "South Asian"),
                      name = "Population") +
  xlab("PC1") +
  ylab("PC2") +
  ggtitle("PCA for Ancestry Estimation")

ggsave("./plots/v4/ancestry_pca_merge3.png")

#### plot study data
ggplot(mpmds2.pop[grep("PA", mpmds2.pop$IID),], aes(C1, C2, color = SuperPop)) +  # PA samples only
  #geom_point(shape = mpmds2.pop[grep("PA", mpmds2.pop$IID),]$SuperPop, size = 2, alpha = 0.5) +
  geom_point(shape = 17, size = 3, alpha = 0.75) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  scale_colour_manual(values = c("1-AfricanAmerican" = "grey1", 
                                 "2-Asian" = "green2", 
                                 "3-Caucasian" = "red3",
                                 "4-Hispanic" = "coral4"),
                      breaks = c("1-AfricanAmerican", "2-Asian", "3-Caucasian", "4-Hispanic"),
                      labels = c("1-Non-Hispanic Black or African American", "2-Asian",
                                 "3-Non-Hispanic White or Caucasian", "4-Hispanic"),
                      name = "Population") +
  xlab("PC1") +
  ylab("PC2") +
  ggtitle("PCA for Ancestry Estimation")

ggsave("./plots/v4/ancestry_pca_PA_merge3.png")

#### plot 1000Genome data
ggplot(mpmds2.pop[!grepl("PA", mpmds2.pop$IID),], aes(C1, C2, color = SuperPop)) + # 1KG samples only
  #geom_point(shape = mpmds2.pop[!grepl("PA", mpmds2.pop$IID),]$SuperPop, size = 2, alpha = 0.5) +
  geom_point(shape = 2, size = 3, alpha = 0.75) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  scale_colour_manual(values = c("AFR" = "deeppink1", 
                                 "AMR" = "orange", 
                                 "EAS" = "deepskyblue1", 
                                 "EUR" = "darkorchid3",
                                 "SAS" = "deepskyblue4"),
                      breaks = c("AFR", "AMR", "EAS", "EUR", "SAS"),
                      labels = c("African", "Ad Mixed American", 
                                 "East Asian", "European", "South Asian"),
                      name = "Population") +
  xlab("PC1") +
  ylab("PC2") +
  ggtitle("PCA for Ancestry Estimation")

ggsave("./plots/v4/ancestry_pca_1KG_merge3.png")





#### screen plot to visualize the percentage of variation explained by each principal component
#### reference: https://rpubs.com/sabrinalutfiyeva/863665
list.files("./PLINK_output_v4", pattern = "PCA")
library(data.table)
library(dplyr)
library(ggplot2)

evec = fread("./PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_PCA.eigenvec")
names(evec) = c("FID", "Sample.ID", "C1", "C2", "C3", "C4", "C5", "C6")

evec.r = merge(evec, meta[, c("Sample.ID", "race_ethn")], by = "Sample.ID", all.x = T)

ggplot(evec.r, aes(C1, C2, color = race_ethn)) + 
  geom_point(shape = 16, size = 2, alpha = 0.8) + 
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 24, hjust = 0.5)) +
  scale_color_viridis_c(name = "Race-ethnicity") +
  xlab("PC1") + 
  ylab("PC2") +
  ggtitle("PCA for Ancestry Cluster 
  computed by PCA")

ggsave("./plots/v4/pca_PCAcomputed.png")


##
eval = fread("./PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_PCA.eigenval")

eval = mutate(eval,PC=as.factor(c(1:6)))
eval = mutate(eval, pve=V1/sum(V1))
eval

ggplot(eval, aes(x=PC, y=pve, group=1)) + 
  geom_point() + 
  geom_line() + 
  theme_bw() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 24, hjust = 0.5)) +
  ylab("Variance Explained") + 
  xlab("Principal Component")

ggsave("./plots/v4/screePlot_PCAcomputed.png")
