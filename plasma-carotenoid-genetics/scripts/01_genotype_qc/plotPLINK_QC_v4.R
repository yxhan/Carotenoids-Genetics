## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# this is the script for plotting GWAS QC results
setwd(CAROT_WORKDIR)
workdir = getwd()

list.files("./PLINK_output_v4", all.files = T)

library(ggplot2)

################################ check basic stats #############################
miss = read.table("./PLINK_output_v4/RAW_DATA_missstat.lmiss", sep = "", header = T)
head(miss)

# Allele frequency statistics
frq = read.table("./PLINK_output_v4/RAW_DATA_mafstat.frq", sep = "", header = T)
head(frq)
maf.0 = frq[(frq$MAF == 0),]    #231792
maf.01 = frq[(frq$MAF <= 0.01),]#408923
maf.05 = frq[(frq$MAF <= 0.05),]#841961

ggplot(frq, aes(MAF)) +
  geom_histogram(bins = 100, color = "black", fill = "grey") +
  geom_vline(xintercept = 0.05, linetype = "dashed", color = "blue") +
  geom_vline(xintercept = 0.01, linetype = "dashed", color = "blue") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  xlab("MAF") +
  ylab("RAW DATA Count") +
  ggtitle("MAF Distribution")

ggsave("./plots/v4/maf_Distribution_rawdata.png")

#Hardy-Weinberg Equilibrium (HWE) test statistics
hwe = read.table("./PLINK_output_v4/RAW_DATA_hwestat.hwe", sep = "", header = T)
head(hwe)
hwe.00001=hwe[(hwe$P < 0.00001),] #20897
hwe.001=hwe[(hwe$P < 0.001),] #75955

ggplot(hwe, aes(P)) +
  geom_histogram(bins = 100, color = "black", fill = "grey") +
  geom_vline(xintercept = 0.00001, linetype = "dashed", color = "blue") +
  geom_vline(xintercept = 0.001, linetype = "dashed", color = "blue") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  xlab("MAF") +
  ylab("RAW DATA Count") +
  ggtitle("HWE P-Value Distribution")

ggsave("./plots/v4/hwe_Distribution_rawdata.png")

################################# Heterozygosity ###############################
het = read.table("./PLINK_output_v4/CarotenoidsGWAS.het", sep = "", header = T)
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

ggsave("./plots/v4/heterozygosity_v4.png")


################################### Relatedness ################################
relat = read.table("./PLINK_output_v4/CarotenoidsGWAS_genome.genome", sep = "", header = T)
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
  ggtitle("Identity by Descent")

ggsave("./plots/v4/relatedness_v4.png")


relat0 = relat[(relat$PI_HAT > 0.9),]
nrow(relat0)

relat1 = relat[(relat$PI_HAT > 0.45 & relat$PI_HAT < 0.9),]
nrow(relat1)

relat2 = relat[(relat$PI_HAT > 0.12 & relat$PI_HAT < 0.25),]
nrow(relat2)

############################# Genome Studio Sample Table #######################
## Sex check from report, Genome Studio and PLINK
samp = read.table("./GenomeStudio_output/SamplesTable.txt", sep = "\t", header = T)
names(samp)
dim(samp)

meta = read.csv("./supporting_files/Aim1datafile_10_1_2021.csv")
names(meta)
dim(meta)
meta$Sample.ID = paste0("PA", meta$participant_id)

plink.sex = read.delim("./PLINK_output_v4/CarotenoidsGWAS_SexCheck.sexcheck", 
                       sep = "", header = T)
names(plink.sex)
dim(plink.sex)
names(plink.sex) = c("FID", "Sample.ID", "PEDSEX", "SNPSEX", "STATUS", "F"  )

samp.m = merge(samp, meta[, c("Sample.ID", "sex_screening")], by = "Sample.ID", all = T)
dim(samp.m)

samp.mp = merge(samp.m, plink.sex[, c("Sample.ID", "SNPSEX")],  by = "Sample.ID", all = T)
df.sex = samp.mp[, c("Sample.ID", "sex_screening", "Gender", "Gender.Est", "SNPSEX")]

write.table(df.sex, "./PLINK_output_v4/CarotenoidsGWAS_SexCheck_meta_GS_PLINK.txt", 
            sep = "\t", quote = F, row.names = F, col.names = T)

####################### Population stratification detection ####################
############################# ancestry cluster ##################################
clus = read.table("./PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_MDS.mds", sep = "", header = T)
head(clus)
names(clus) = c("FID", "Sample.ID", "SOL", "C1", "C2", "C3", "C4", "C5", "C6")

clus.r = merge(clus, meta[, c("Sample.ID", "race_ethn")], by = "Sample.ID", all.x = T)
table(clus.r$race_ethn)

library(ggrepel)

ggplot(clus.r, aes(C1, C2, color = race_ethn)) +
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
  ggtitle("PCA for Ancestry Cluster")

ggsave("./plots/v4/pca_label.png")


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
mpmds2.pop.study[(mpmds2.pop.study$SuperPop.y == "1"),]$SuperPop.y = c("1-Non-Hispanic Black")
mpmds2.pop.study[(mpmds2.pop.study$SuperPop.y == "2"),]$SuperPop.y = c("2-Asian")
mpmds2.pop.study[(mpmds2.pop.study$SuperPop.y == "3"),]$SuperPop.y = c("3-Non-Hispanic White")
mpmds2.pop.study[(mpmds2.pop.study$SuperPop.y == "4"),]$SuperPop.y = c("4-Hispanic")

# merge back with the 1KG data
mpmds2.pop = rbind(mpmds2.pop.study, mpmds2.pop[!grepl("PA", mpmds2.pop$IID),])
names(mpmds2.pop) = c("IID", "FID", "SOL", "C1", "C2", "C3", "C4", "C5", "C6", "SEX.x", "SuperPop.x", "SEX", "SuperPop", "Population")
head(mpmds2.pop)
dim(mpmds2.pop)

mpmds2.pop$SuperPop = as.factor(mpmds2.pop$SuperPop)

write.table(mpmds2.pop, "./PLINK_output_v4/CarotenoidsGWAS_mpmds2.pop.txt", 
            sep = "\t", quote = F, row.names = F, col.names = T)

library(ggplot2)

#### plot merged data - grey 1000Genome data
ggplot(mpmds2.pop, aes(C1, C2, color = SuperPop)) +
  #geom_point(shape = mpmds2.pop$SuperPop, size = 2, alpha = 0.5) +
  geom_point(shape = 5, size = 5, alpha = 1) +
  geom_point(data = mpmds2.pop[grep("PA", mpmds2.pop$IID),], shape = 17, size = 7, alpha = 0.8) +
  theme_classic() +
  theme(text = element_text(size = 28),
        axis.text = element_text(size = 24),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position=c(0.8,0.8)) +
        scale_colour_manual(values = c("AFR" = "grey", "1-Non-Hispanic Black" = "blue1", 
                                       "AMR" = "grey", "2-Asian" = "green2", 
                                       "3-Non-Hispanic White" = "red3","EAS" = "grey", 
                                       "EUR" = "grey",
                                       "4-Hispanic" = "coral4",  "SAS" = "grey"),
                            breaks = c("AFR", "1-Non-Hispanic Black", "AMR", "2-Asian", "3-Non-Hispanic White",
                                       "EAS", "EUR", "4-Hispanic", "SAS"),
                            labels = c("African", "1-Non-Hispanic Black", "Ad Mixed American", "2-Asian",
                                       "3-Non-Hispanic White", "East Asian", "European", "4-Hispanic", "South Asian"),
                            name = "Race-Ethnicity Group") +
  xlab("Principal Component 1") +
  ylab("Principal Component 2")
  #ggtitle("Ancestry Estimation by PCA")

ggsave("./plots/v4/ancestry_pca_merge3_grey_1KG_shape_label.png")
# labels = c("African", "1-Non-Hispanic Black or African American", "Ad Mixed American", "2-Asian",
#           "3-Non-Hispanic White or Caucasian", "East Asian", "European", "4-Hispanic", "South Asian"),

#### plot merged data
ggplot(mpmds2.pop, aes(C1, C2, color = SuperPop)) +
  #geom_point(shape = mpmds2.pop$SuperPop, size = 2, alpha = 0.5) +
  geom_point(shape = 2, size = 5, alpha = 0.75) +
  geom_point(data = mpmds2.pop[grep("PA", mpmds2.pop$IID),], shape = 17, size = 7, alpha = 0.75) +
  #geom_text(data = subset(mpmds2.pop, grepl("PA", IID)), aes(label = IID), vjust = 1, hjust = 2) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1070"), size = 6, color = "coral4", box.padding = 1, nudge_x = 0.025, nudge_y = -0.01) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA2085"), size = 6, color = "coral4", box.padding = 1, nudge_x = 0.025, nudge_y = -0.01) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1003"), size = 6, color = "green", box.padding = 1, nudge_x = 0.05, nudge_y = -0.005) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA2029"), size = 6, color = "green", box.padding = 1, nudge_x = 0.05, nudge_y = 0.005) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1100"), size = 6, color = "deeppink1", box.padding = 1, nudge_x = 0.025, nudge_y = -0.01) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1014"), size = 6, color = "deeppink1", box.padding = 1, nudge_x = 0.025, nudge_y = -0.01) +
  theme_classic() +
  theme(text = element_text(size = 30),
        axis.text = element_text(size = 30),
        plot.title = element_text(size = 30, hjust = 0.5),
        legend.position=c(0.8,0.8)) +
        scale_colour_manual(values = c("AFR" = "deeppink1", "1-Non-Hispanic Black" = "grey1", 
                                       "AMR" = "orange", "2-Asian" = "green2", 
                                       "3-Non-Hispanic White" = "red3","EAS" = "deepskyblue1", 
                                       "EUR" = "darkorchid3",
                                       "4-Hispanic" = "coral4",  "SAS" = "deepskyblue4"),
                            breaks = c("AFR", "1-Non-Hispanic Black", "AMR", "2-Asian", "3-Non-Hispanic White",
                                       "EAS", "EUR", "4-Hispanic", "SAS"),
                            labels = c("AFR", "1-Non-Hispanic Black", "AMR", "2-Asian",
                                       "3-Non-Hispanic White", "EAS", "EUR", "4-Hispanic", "SAS"),
                            name = "Population") + 
  xlab("PC 1: variance explained = 48.5%") +
  ylab("PC 2: variance explained = 28.3%")
  #ggtitle("Ancestry Estimation by PCA")

ggsave("./plots/v4/ancestry_pca_merge3_shape_label.png")
ggsave("./plots/v4/ancestry_pca_merge3_shape_label_mds.png")


################################################################################
#### plot merged data
ggplot(mpmds2.pop, aes(C1, C2, color = SuperPop)) +
  #geom_point(shape = mpmds2.pop$SuperPop, size = 2, alpha = 0.5) +
  geom_point(shape = 2, size = 5, alpha = 0.75) +
  geom_point(data = mpmds2.pop[grep("PA", mpmds2.pop$IID),], shape = 17, size = 7, alpha = 0.75) +
  #geom_text(data = subset(mpmds2.pop, grepl("PA", IID)), aes(label = IID), vjust = 1, hjust = 2) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1070"), size = 8, color = "coral4", box.padding = 1, nudge_x = 0.025, nudge_y = -0.01) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA2085"), size = 8, color = "coral4", box.padding = 1, nudge_x = 0.025, nudge_y = -0.01) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1003"), size = 8, color = "green", box.padding = 1, nudge_x = 0.05, nudge_y = -0.005) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA2029"), size = 8, color = "green", box.padding = 1, nudge_x = 0.05, nudge_y = 0.005) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1100"), size = 8, color = "deeppink1", box.padding = 1, nudge_x = 0.025, nudge_y = -0.01) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1014"), size = 8, color = "deeppink1", box.padding = 1, nudge_x = 0.025, nudge_y = -0.01) +
  theme_classic() +
  theme(text = element_text(size = 30),
        axis.text = element_text(size = 30),
        legend.position=c(0.815,0.815)) +
  annotate("text", x = -0.0475, y = 0.085, label = "EAS", color = "deepskyblue1", size = 10) +
  annotate("text", x = -0.0575, y = -0.060, label = "EUR", color = "darkorchid3", size = 10) +
  annotate("text", x = 0.1, y = 0.015, label = "AFR", color = "deeppink1", size = 10) +
  annotate("text", x = -0.005, y = -0.05, label = "AMR", color = "orange", size = 10) +
  annotate("text", x = -0.02, y = -0.01, label = "SAS", color = "deepskyblue4", size = 10) +
  scale_colour_manual(values = c("AFR" = "deeppink1", "1-Non-Hispanic Black" = "grey1", 
                                 "AMR" = "orange", "2-Asian" = "green2", 
                                 "3-Non-Hispanic White" = "red3","EAS" = "deepskyblue1", 
                                 "EUR" = "darkorchid3",
                                 "4-Hispanic" = "coral4",  "SAS" = "deepskyblue4"),
                      breaks = c("AFR", "1-Non-Hispanic Black", "AMR", "2-Asian", 
                                 "3-Non-Hispanic White", "EAS", "EUR", "4-Hispanic", "SAS"),
                      labels = c("AFR", "Non-Hispanic Black", "AMR", "Asian",
                                 "Non-Hispanic White", "EAS", "EUR", "Hispanic", "SAS"),
                      name = "Race & Ethnicity Groups") + 
  xlab("PC 1: variance explained = 48.5%") +
  ylab("PC 2: variance explained = 28.3%")

ggsave("./plots/v4/ancestry_pca_merge3_shape_label_mds_4manuscript.png")


################################################################################
#### plot merged data
ggplot(mpmds2.pop, aes(C1, C2, color = SuperPop)) +
  #geom_point(shape = mpmds2.pop$SuperPop, size = 2, alpha = 0.5) +
  geom_point(shape = 5, size = 5, alpha = 0.75) +
  geom_point(data = mpmds2.pop[grep("PA", mpmds2.pop$IID),], shape = 17, size = 7, alpha = 0.75) +
  #geom_text(data = subset(mpmds2.pop, grepl("PA", IID)), aes(label = IID), vjust = 1, hjust = 2) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1070"), size = 8, color = "coral4", box.padding = 1, nudge_x = 0.025, nudge_y = -0.01) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA2085"), size = 8, color = "coral4", box.padding = 1, nudge_x = 0.025, nudge_y = -0.01) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1003"), size = 8, color = "green", box.padding = 1, nudge_x = 0.05, nudge_y = -0.005) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA2029"), size = 8, color = "green", box.padding = 1, nudge_x = 0.05, nudge_y = 0.005) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1100"), size = 8, color = "deeppink1", box.padding = 1, nudge_x = 0.025, nudge_y = -0.01) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1014"), size = 8, color = "deeppink1", box.padding = 1, nudge_x = 0.025, nudge_y = -0.01) +
  theme_classic() +
  theme(text = element_text(size = 30),
        axis.text = element_text(size = 30),
        legend.position=c(0.815,0.815)) +
  annotate("text", x = -0.0475, y = 0.085, label = "EAS", color = "black", size = 10) +
  annotate("text", x = -0.0575, y = -0.060, label = "EUR", color = "black", size = 10) +
  annotate("text", x = 0.1, y = 0.015, label = "AFR", color = "black", size = 10) +
  annotate("text", x = -0.005, y = -0.05, label = "AMR", color = "black", size = 10) +
  annotate("text", x = -0.02, y = -0.01, label = "SAS", color = "black", size = 10) +
  scale_colour_manual(values = c("AFR" = "grey", "1-Non-Hispanic Black" = "grey1", 
                                 "AMR" = "grey", "2-Asian" = "green2", 
                                 "3-Non-Hispanic White" = "red3","EAS" = "grey", 
                                 "EUR" = "grey",
                                 "4-Hispanic" = "coral4",  "SAS" = "grey"),
                      breaks = c("AFR", "1-Non-Hispanic Black", "AMR", "2-Asian", 
                                 "3-Non-Hispanic White", "EAS", "EUR", "4-Hispanic", "SAS"),
                      labels = c("AFR", "Non-Hispanic Black", "AMR", "Asian",
                                 "Non-Hispanic White", "EAS", "EUR", "Hispanic", "SAS"),
                      name = "Race & Ethnicity Groups") + 
  xlab("PC 1: variance explained = 48.5%") +
  ylab("PC 2: variance explained = 28.3%")

ggsave("./plots/v4/ancestry_pca_merge3_shape_label_mds_4manuscript_grey2.png")


################################################################################

################################################################################
#### plot merged data
library(ggrepel)
library(ggplot2)

mpmds2.pop = read.table("./PLINK_output_v4/CarotenoidsGWAS_mpmds2.pop.txt", header = T, sep = "\t")
mpmds2.pop = mpmds2.pop[,c("IID", "C1", "C2", "SuperPop")]
mpmds2.pop$SuperPop = as.factor(mpmds2.pop$SuperPop)

ggplot(mpmds2.pop, aes(x = C1, y = C2, color = SuperPop, shape = SuperPop)) +
  geom_point(size = 8, show.legend = TRUE) +
  #geom_point(shape = 5, size = 5, alpha = 0.75) +
  #geom_point(data = mpmds2.pop[!grep("PA", mpmds2.pop$IID),], shape = SuperPop, size = 7, alpha = 0.75) +
  geom_point(data = mpmds2.pop[grep("PA", mpmds2.pop$IID),], shape = 16, size = 8, alpha = 0.75) +
  #geom_text(data = subset(mpmds2.pop, grepl("PA", IID)), aes(label = IID), vjust = 1, hjust = 2) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1070"), size = 8, color = "#31688E", box.padding = 1, nudge_x = 0.03, nudge_y = -0.01) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA2085"), size = 8, color = "#31688E", box.padding = 1, nudge_x = 0.03, nudge_y = -0.01) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1003"), size = 8, color = "#440154", box.padding = 1, nudge_x = 0.06, nudge_y = -0.01) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA2029"), size = 8, color = "#440154", box.padding = 1, nudge_x = 0.06, nudge_y = -0.0) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1100"), size = 8, color = "#35B779", box.padding = 1, nudge_x = 0.02, nudge_y = -0.015) +
  geom_text_repel(aes(label = IID), data = ~ subset(., IID == "PA1014"), size = 8, color = "#35B779", box.padding = 1, nudge_x = 0.02, nudge_y = -0.015) +
  theme_classic() +
  theme(text = element_text(size = 36),
        axis.text = element_text(size = 36),
        legend.position = c(0.8, 0.8)) +
  annotate("text", x = -0.045, y = 0.085, label = "EAS", color = "grey2", size = 10) +
  annotate("text", x = -0.06, y = -0.060, label = "EUR", color = "grey2", size = 10) +
  annotate("text", x = 0.1, y = -0.015, label = "AFR", color = "grey2", size = 10) +
  annotate("text", x = -0.0025, y = -0.05, label = "AMR", color = "grey2", size = 10) +
  annotate("text", x = -0.01, y = 0.0, label = "SAS", color = "grey2", size = 10) +
  #scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  scale_colour_manual(values = c("2-Asian" = "#440154",
                                 "4-Hispanic" = "#31688E",
                                 "1-Non-Hispanic Black" = "#35B779",
                                 "3-Non-Hispanic White" = "#FDE725",
                                 "AFR" = "grey2", "AMR" = "grey2", "EAS" = "grey2", "EUR" = "grey2", "SAS" = "grey2"),
                      breaks = c("2-Asian",
                                 "4-Hispanic", 
                                 "1-Non-Hispanic Black",
                                 "3-Non-Hispanic White", 
                                 "AFR", "AMR", "EAS", "EUR", "SAS"),
                      labels = c("Asian",
                                 "Hispanic",
                                 "Non-Hispanic Black",
                                 "Non-Hispanic White",
                                  "AFR", "AMR", "EAS", "EUR", "SAS"),
                      name = "Race & Ethnicity") +
  scale_shape_manual(values = c("2-Asian" = 17, 
                                "4-Hispanic" = 19, 
                                "1-Non-Hispanic Black" = 15, 
                                "3-Non-Hispanic White" = 18,
                                "AFR" = 0, 
                                "AMR" = 1, 
                                "EAS" = 2, 
                                "EUR" = 5, 
                                "SAS" = 6),
                     labels = c("Asian",
                                "Hispanic",
                                "Non-Hispanic Black",
                                "Non-Hispanic White",
                                "AFR", "AMR", "EAS", "EUR", "SAS"),
                     name = "Race & Ethnicity") +
  xlab("Dimension 1 (48.5% of variance)") +
  ylab("Dimension 2 (28.3% of variance)")

ggsave("./plots/v4/ancestry_mds_merge3_shape_label_mds_4manuscript_grey2_shape.png")


# asterisk
base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.position = c(0.8, 1),
    legend.justification = "top",
    legend.direction = "vertical",
    legend.key.size = unit(4, "mm"),   # slightly smaller keys
    legend.spacing.y = unit(1, "mm"),
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 7),
    legend.background = element_rect(fill = NA, color = NA),
    legend.box.background = element_rect(fill = NA, color = NA),
    plot.margin = margin(t = 5, r = 6, b = 5, l = 6, unit = "pt")
  )

ggplot(mpmds2.pop, aes(x = C1, y = C2, color = SuperPop, shape = SuperPop)) +
  geom_point(size = 8, show.legend = TRUE) +
  geom_point(data = mpmds2.pop[grep("PA", mpmds2.pop$IID),], shape = 16, size = 8, alpha = 0.75) +
  #geom_text(data = subset(mpmds2.pop, grepl("PA", IID)), aes(label = IID), vjust = 1, hjust = 2) +
  geom_text_repel(aes(label = paste0("*")), data = ~ subset(., IID == "PA1070"), size = 10, color = "#31688E", box.padding = 1, nudge_x = 0.03, nudge_y = -0.01) +
  geom_text_repel(aes(label = paste0("*")), data = ~ subset(., IID == "PA2085"), size = 10, color = "#31688E", box.padding = 1, nudge_x = 0.03, nudge_y = -0.01) +
  geom_text_repel(aes(label = paste0("*")), data = ~ subset(., IID == "PA1003"), size = 10, color = "#440154", box.padding = 1, nudge_x = 0.06, nudge_y = -0.01) +
  geom_text_repel(aes(label = paste0("*")), data = ~ subset(., IID == "PA2029"), size = 10, color = "#440154", box.padding = 1, nudge_x = 0.06, nudge_y = -0.0) +
  geom_text_repel(aes(label = paste0("*")), data = ~ subset(., IID == "PA1100"), size = 10, color = "#35B779", box.padding = 1, nudge_x = 0.02, nudge_y = -0.015) +
  geom_text_repel(aes(label = paste0("*")), data = ~ subset(., IID == "PA1014"), size = 10, color = "#35B779", box.padding = 1, nudge_x = 0.02, nudge_y = -0.015) +
  base_theme_nc +
  annotate("text", x = -0.045, y = 0.085, label = "EAS", color = "grey2", size = 10) +
  annotate("text", x = -0.06, y = -0.060, label = "EUR", color = "grey2", size = 10) +
  annotate("text", x = 0.1, y = -0.015, label = "AFR", color = "grey2", size = 10) +
  annotate("text", x = -0.0025, y = -0.05, label = "AMR", color = "grey2", size = 10) +
  annotate("text", x = -0.01, y = 0.0, label = "SAS", color = "grey2", size = 10) +
  #scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  scale_colour_manual(values = c("2-Asian" = "#440154",
                                 "4-Hispanic" = "#31688E",
                                 "1-Non-Hispanic Black" = "#35B779",
                                 "3-Non-Hispanic White" = "#FDE725",
                                 "AFR" = "grey2", "AMR" = "grey2", "EAS" = "grey2", "EUR" = "grey2", "SAS" = "grey2"),
                      breaks = c("2-Asian",
                                 "4-Hispanic", 
                                 "1-Non-Hispanic Black",
                                 "3-Non-Hispanic White", 
                                 "AFR", "AMR", "EAS", "EUR", "SAS"),
                      labels = c("Asian",
                                 "Hispanic",
                                 "Non-Hispanic Black",
                                 "Non-Hispanic White",
                                 "AFR", "AMR", "EAS", "EUR", "SAS"),
                      name = "Race & Ethnicity\n/Superpopulations") +
  scale_shape_manual(values = c("2-Asian" = 17, 
                                "4-Hispanic" = 19, 
                                "1-Non-Hispanic Black" = 15, 
                                "3-Non-Hispanic White" = 18,
                                "AFR" = 0, 
                                "AMR" = 1, 
                                "EAS" = 2, 
                                "EUR" = 5, 
                                "SAS" = 6),
                     labels = c("Asian",
                                "Hispanic",
                                "Non-Hispanic Black",
                                "Non-Hispanic White",
                                "AFR", "AMR", "EAS", "EUR", "SAS"),
                     name = "Race & Ethnicity\n/Superpopulations") +
  xlab("Dimension 1 (48.5% of variance)") +
  ylab("Dimension 2 (28.3% of variance)")

#ggsave("./plots/v4/ancestry_mds_merge3_shape_label_mds_4manuscript_grey2_shape_asterisk.png")

p =
ggplot(mpmds2.pop, aes(x = C1, y = C2, color = SuperPop, shape = SuperPop)) +
  geom_point(size = 3, show.legend = TRUE) +                                   # reduced from 8 -> 3
  geom_point(data = mpmds2.pop[grep("PA", mpmds2.pop$IID),], shape = 16, size = 3, alpha = 0.75) +
  #geom_text(data = subset(mpmds2.pop, grepl("PA", IID)), aes(label = IID), vjust = 1, hjust = 2) +
  geom_text_repel(aes(label = paste0("*")), data = ~ subset(., IID == "PA1070"),
                  size = 5, color = "#31688E", box.padding = 1, nudge_x = 0.03, nudge_y = -0.01) +
  geom_text_repel(aes(label = paste0("*")), data = ~ subset(., IID == "PA2085"),
                  size = 5, color = "#31688E", box.padding = 1, nudge_x = 0.03, nudge_y = -0.01) +
  geom_text_repel(aes(label = paste0("*")), data = ~ subset(., IID == "PA1003"),
                  size = 5, color = "#440154", box.padding = 1, nudge_x = 0.06, nudge_y = -0.01) +
  geom_text_repel(aes(label = paste0("*")), data = ~ subset(., IID == "PA2029"),
                  size = 5, color = "#440154", box.padding = 1, nudge_x = 0.06, nudge_y = -0.0) +
  geom_text_repel(aes(label = paste0("*")), data = ~ subset(., IID == "PA1100"),
                  size = 5, color = "#35B779", box.padding = 1, nudge_x = 0.02, nudge_y = -0.015) +
  geom_text_repel(aes(label = paste0("*")), data = ~ subset(., IID == "PA1014"),
                  size = 5, color = "#35B779", box.padding = 1, nudge_x = 0.02, nudge_y = -0.015) +
  base_theme_nc +                                                              # use your Nature Communications base theme
  # small extra theme tweak so axis text/labels use the same family & sizes (optional)
  theme(axis.title = element_text(size = 8),
        axis.text  = element_text(size = 7)) +
  annotate("text", x = -0.045, y = 0.085, label = "EAS", color = "grey2", size = 3.5) +
  annotate("text", x = -0.06, y = -0.060, label = "EUR", color = "grey2", size = 3.5) +
  annotate("text", x = 0.1, y = -0.015, label = "AFR", color = "grey2", size = 3.5) +
  annotate("text", x = -0.0025, y = -0.05, label = "AMR", color = "grey2", size = 3.5) +
  annotate("text", x = -0.01, y = 0.0, label = "SAS", color = "grey2", size = 3.5) +
  scale_colour_manual(values = c("2-Asian" = "#440154",
                                 "4-Hispanic" = "#31688E",
                                 "1-Non-Hispanic Black" = "#35B779",
                                 "3-Non-Hispanic White" = "#FDE725",
                                 "AFR" = "grey2", "AMR" = "grey2", "EAS" = "grey2", "EUR" = "grey2", "SAS" = "grey2"),
                      breaks = c("2-Asian",
                                 "4-Hispanic", 
                                 "1-Non-Hispanic Black",
                                 "3-Non-Hispanic White", 
                                 "AFR", "AMR", "EAS", "EUR", "SAS"),
                      labels = c("Asian",
                                 "Hispanic",
                                 "Non-Hispanic Black",
                                 "Non-Hispanic White",
                                 "AFR", "AMR", "EAS", "EUR", "SAS"),
                      name = "Race & Ethnicity/\nSuperpopulations") +
  scale_shape_manual(values = c("2-Asian" = 17, 
                                "4-Hispanic" = 19, 
                                "1-Non-Hispanic Black" = 15, 
                                "3-Non-Hispanic White" = 18,
                                "AFR" = 0, 
                                "AMR" = 1, 
                                "EAS" = 2, 
                                "EUR" = 5, 
                                "SAS" = 6),
                     labels = c("Asian",
                                "Hispanic",
                                "Non-Hispanic Black",
                                "Non-Hispanic White",
                                "AFR", "AMR", "EAS", "EUR", "SAS"),
                     name = "Race & Ethnicity/\nSuperpopulations") +
  xlab("Dimension 1 (48.5% of variance)") +
  ylab("Dimension 2 (28.3% of variance)")

ggsave("./plots/v4/ancestry_mds_merge3_shape_label_mds_4manuscript_grey2_shape_asterisk_plasma.png", p,
       width = 170, height = 100, units = "mm", dpi = 600)
################################################################################



#### plot study data
ggplot(mpmds2.pop[grep("PA", mpmds2.pop$IID),], aes(C1, C2, color = SuperPop)) +  # PA samples only
  #geom_point(shape = mpmds2.pop[grep("PA", mpmds2.pop$IID),]$SuperPop, size = 2, alpha = 0.5) +
  geom_point(shape = 17, size = 3, alpha = 0.75) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5)) +
  scale_colour_manual(values = c("1-Non-Hispanic Black" = "grey1", 
                                 "2-Asian" = "green2", 
                                 "3-Non-Hispanic White" = "red3",
                                 "4-Hispanic" = "coral4"),
                      breaks = c("1-Non-Hispanic Black", "2-Asian", "3-Non-Hispanic White", "4-Hispanic"),
                      labels = c("1-Non-Hispanic Black", "2-Asian",
                                 "3-Non-Hispanic White", "4-Hispanic"),
                      name = "Population") +
  xlab("PC1") +
  ylab("PC2") +
  ggtitle("Ancestry Estimation by PCA")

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





#### scree plot to visualize the percentage of variation explained by each principal component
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
  xlab("Dimensions")

ggsave("./plots/v4/screePlot_MDScomputed.png")
