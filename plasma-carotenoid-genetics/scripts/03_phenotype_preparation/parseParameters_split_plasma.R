## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
setwd(CAROT_WORKDIR)
workdir = getwd()

list.files("./supporting_files", all.files = T)

# original parameters file
dat = read.csv("./supporting_files/Aim1datafile 10_1_2021_nem.csv", header = T)
names(dat)

dat$IID = paste0("PA", dat$participant_id)

# get the FID from previous used file, FID originally are from .fam files of the genotyping data
para = read.delim("./supporting_files/parameters_from_Aim1datafile.txt", header = T)
names(para)

dat = merge(dat, para[, c("IID", "FID")], by = "IID", all.x = T)

# get the PCA component/cluster values
mds = read.table("./PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_MDS.mds", header = T)
names(mds)

dat = merge(dat, mds[, c("IID", "C1", "C2", "C3")], by = "IID", all.y = T)

# log2 scaling
dat$log2_serumcarotenoid = log2(dat$serumcarotenoid_mcg.dL)
dat$log2_Serumalpha_Carotene = log2(dat$Serumalpha_Carotene_mcg.dL)
dat$log2_SerumTotal_beta_Carotene = log2(dat$SerumTotal_beta_Carotene_mcg.dL)
dat$log2_SerumTotal_Lycopene = log2(dat$SerumTotal_Lycopene_mcg.dL)
dat$log2_Serumcryptoxanthin = log2(dat$Serumcryptoxanthin_mcg.dL)
dat$log2_Serumlutein_zeaxanthin = log2(dat$Serumlutein_zeaxanthin_mcg.dL)

dat$log2_foodcarotenoid = log2(dat$foodcarotenoid)
dat$log2_food_bcar = log2(dat$food_bcar_wo_mcg.d)
dat$log2_food_acar = log2(dat$food_acar_wo_mcg.d)
dat$log2_food_bcryp = log2(dat$food_bcryp_wo_mcg.d)
dat$log2_food_lyco = log2(dat$food_lyco_wo_mcg.d)
dat$log2_food_lut = log2(dat$food_lut_wo_mcg.d)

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

# write files as model testing input file - phenotype
write.table(dat[order(dat$FID),][, c("FID", "IID", "log2_serumcarotenoid")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_serumcarotenoid.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "skincarotenoid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "log2_Serumalpha_Carotene")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_SerumalphaCarotene.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "log2_SerumTotal_beta_Carotene")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_beta_Carotene.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "log2_SerumTotal_Lycopene")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_Lycopene.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "log2_Serumcryptoxanthin")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_Serumcryptoxanthin.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "log2_Serumlutein_zeaxanthin")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_Serumlutein_zeaxanthin.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

########################################################################################################
# write files as phenotype input file for heritability testing for each ancestry group
write.table(dat[order(dat$FID),][dat$race_ethn == 4,][, c("FID", "IID", "log2_serumcarotenoid")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_serumcarotenoid_race_ethn4.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][dat$race_ethn == 4,][, c("FID", "IID", "log2_Serumalpha_Carotene")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_SerumalphaCarotene_race_ethn4.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][dat$race_ethn == 4,][, c("FID", "IID", "log2_SerumTotal_beta_Carotene")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_beta_Carotene_race_ethn4.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][dat$race_ethn == 4,][, c("FID", "IID", "log2_SerumTotal_Lycopene")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_Lycopene_race_ethn4.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][dat$race_ethn == 4,][, c("FID", "IID", "log2_Serumcryptoxanthin")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_Serumcryptoxanthin_race_ethn4.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][dat$race_ethn == 4,][, c("FID", "IID", "log2_Serumlutein_zeaxanthin")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_Serumlutein_zeaxanthin_race_ethn4.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][dat$race_ethn == 4,][, c("FID", "IID", "skincarotenoid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn4.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)



########################################################################################################
dat$race_ethn_mds = dat$race_ethn
dat[dat$IID == "PA1100",]$race_ethn_mds = "1"
dat[dat$IID == "PA1014",]$race_ethn_mds = "1"
dat[dat$IID == "PA1003",]$race_ethn_mds = "2"
dat[dat$IID == "PA2029",]$race_ethn_mds = "2"
dat[dat$IID == "PA1070",]$race_ethn_mds = "4"
dat[dat$IID == "PA2085",]$race_ethn_mds = "4"
names(dat)
# > table(dat$race_ethn)
# 1  2  3  4 
# 59 51 70 27 
# > table(dat$race_ethn_mds)
# 1  2  3  4 
# 61 52 66 28 

# write files as phenotype input file for heritability testing for each MDS adjusted ancestry group
write.table(dat[order(dat$FID),][dat$race_ethn_mds == 1,][, c("FID", "IID", "log2_serumcarotenoid")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_serumcarotenoid_race_ethn_mds1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][dat$race_ethn_mds == 1,][, c("FID", "IID", "log2_Serumalpha_Carotene")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_SerumalphaCarotene_race_ethn_mds1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][dat$race_ethn_mds == 1,][, c("FID", "IID", "log2_SerumTotal_beta_Carotene")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_beta_Carotene_race_ethn_mds1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][dat$race_ethn_mds == 1,][, c("FID", "IID", "log2_SerumTotal_Lycopene")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_Lycopene_race_ethn_mds1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][dat$race_ethn_mds == 1,][, c("FID", "IID", "log2_Serumcryptoxanthin")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_Serumcryptoxanthin_race_ethn_mds1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][dat$race_ethn_mds == 1,][, c("FID", "IID", "log2_Serumlutein_zeaxanthin")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_Serumlutein_zeaxanthin_race_ethn_mds1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][dat$race_ethn_mds == 1,][, c("FID", "IID", "skincarotenoid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn_mds1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

########################################################################################################

########################################################################################################
# write files as phenotype input file for heritability testing for EAS and SAS ancestry group
dat.asian = dat[dat$race_ethn_mds == 2,]

# decide the cutoff by plotting the race_ethn cluster instead of using the PCA against 1KG
library(ggplot2)
ggplot(dat, aes(C1, C2, color = race_ethn_mds)) +
  geom_point(shape = 16, size = 5, alpha = 0.75) 

dat.asian$race_ethn_mds_es = "EAS"
dat.asian[(dat.asian$C2 <= -0.03),]$race_ethn_mds_es = "SAS"  

#
dat.EAS = dat.asian[(dat.asian$C2 > -0.03),]
dat.SAS = dat.asian[(dat.asian$C2 <= -0.03),]

dat.EAS = dat.EAS[order(dat.EAS$FID),]
dat.SAS = dat.SAS[order(dat.SAS$FID),]

table(dat.asian$race_ethn_mds_es)

###############################################################################################################
##################################### plot the EAS and SAS phenotype distribution 10-03-2024 ##################
library(ggplot2)

base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.position = c(0.85, 1),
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

# log2_serumcarotenoid
t.test(dat.asian[dat.asian$race_ethn_mds_es == "EAS",]$log2_serumcarotenoid, 
       dat.asian[dat.asian$race_ethn_mds_es == "SAS",]$log2_serumcarotenoid, paired = F)

ggplot(dat.asian, aes(x = log2_serumcarotenoid, group = race_ethn_mds_es, fill = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.5, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 32),
        legend.text = element_text(size = 32),
        legend.position = c(0.75, 0.85)) +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"),
                    name = "Race & Ethnicity") +
  labs(x = "Log2 Scaled Plasma Carotenoid Concentration (mcg/dL)",
       y = "Density")
  #title = "Scaled Serum Carotenoid Density")
  # annotate(geom="text", size=8, x=7.8, y=0.75, label="Welch's Two-Samples t-test:
  #         EAS vs SAS p-value = 0.08841")

#ggsave("./plots/meta_log2serumcarotenoid_density_AS.png")

p_log2_serum_as = 
ggplot(dat.asian, aes(x = log2_serumcarotenoid,
                 color = factor(race_ethn_mds_es),
                 fill  = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  labs(x = expression(Log[2]~"Plasma Carotenoid Concentration (mcg/dL)"),
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity") +
  scale_color_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity")

ggsave("./plots/meta_log2serumcarotenoid_density_AS_plasma.png", p_log2_serum_as,
       width = 85, height = 60, units = "mm", dpi = 600)

# log2_SerumTotal_Lycopene
t.test(dat.asian[dat.asian$race_ethn_mds_es == "EAS",]$log2_SerumTotal_Lycopene, 
       dat.asian[dat.asian$race_ethn_mds_es == "SAS",]$log2_SerumTotal_Lycopene, paired = F)

ggplot(dat.asian, aes(x = log2_SerumTotal_Lycopene, group = race_ethn_mds_es, fill = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 32),
        legend.text = element_text(size = 32),
        legend.position = "none") +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"),
                    name = "Race & Ethnicity") +
  labs(x = "Log2 Scaled Plasma Lycopene Concentration (mcg/dL)",
       y = "Density")
  #title = "Scaled Serum Carotenoid Density")
  #annotate(geom="text", size=8, x=7.9, y=0.7, label="Welch's Two-Samples t-test:
  #        EAS vs SAS p-value = 0.08841")

ggsave("./plots/meta_log2_SerumTotal_Lycopene_density_AS.png")

p_log2_lycopene_as = 
  ggplot(dat.asian, aes(x = log2_SerumTotal_Lycopene,
                        color = factor(race_ethn_mds_es),
                        fill  = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  labs(x = expression(Log[2]~"Plasma Lycopene Concentration (mcg/dL)"),
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity") +
  scale_color_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity")

ggsave("./plots/meta_log2serumTotal_Lycopene_density_AS_plasma.png", p_log2_lycopene_as,
       width = 85, height = 60, units = "mm", dpi = 600)

# log2_Serumalpha_Carotene
t.test(dat.asian[dat.asian$race_ethn_mds_es == "EAS",]$log2_Serumalpha_Carotene, 
       dat.asian[dat.asian$race_ethn_mds_es == "SAS",]$log2_Serumalpha_Carotene, paired = F)

ggplot(dat.asian, aes(x = log2_Serumalpha_Carotene, group = race_ethn_mds_es, fill = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 32),
        legend.text = element_text(size = 32),
        legend.position = "none") +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"),
                    name = "Race & Ethnicity") +
  labs(x = "Log2 Scaled Plasma alpha-Carotene Concentration (mcg/dL)",
       y = "Density")
#title = "Scaled Serum Carotenoid Density")
#annotate(geom="text", size=8, x=7.9, y=0.7, label="Welch's Two-Samples t-test:
#        EAS vs SAS p-value = 0.08841")

ggsave("./plots/meta_log2_Serumalpha_Carotene_density_AS.png")

p_log2_alpha_Carotene_as = 
  ggplot(dat.asian, aes(x = log2_Serumalpha_Carotene,
                        color = factor(race_ethn_mds_es),
                        fill  = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  labs(x = expression(Log[2]~"Plasma"~alpha*"-Carotene Concentration (mcg/dL)"),
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity") +
  scale_color_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity")

ggsave("./plots/meta_log2serumalpha_Carotene_density_AS_plasma.png", p_log2_alpha_Carotene_as,
       width = 85, height = 60, units = "mm", dpi = 600)

# log2_SerumTotal_beta_Carotene
t.test(dat.asian[dat.asian$race_ethn_mds_es == "EAS",]$log2_SerumTotal_beta_Carotene, 
       dat.asian[dat.asian$race_ethn_mds_es == "SAS",]$log2_SerumTotal_beta_Carotene, paired = F)

ggplot(dat.asian, aes(x = log2_SerumTotal_beta_Carotene, group = race_ethn_mds_es, fill = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 32),
        legend.text = element_text(size = 32),
        legend.position = "none") +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"),
                    name = "Race & Ethnicity") +
  labs(x = "Log2 Scaled Plasma beta-Carotene Concentration (mcg/dL)",
       y = "Density")
#title = "Scaled Serum Carotenoid Density")
#annotate(geom="text", size=8, x=7.9, y=0.7, label="Welch's Two-Samples t-test:
#        EAS vs SAS p-value = 0.08841")

ggsave("./plots/meta_log2_SerumTotal_beta_Carotene_density_AS.png")

p_log2_beta_Carotene_as = 
  ggplot(dat.asian, aes(x = log2_SerumTotal_beta_Carotene,
                        color = factor(race_ethn_mds_es),
                        fill  = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  labs(x = expression(Log[2]~"Plasma"~beta*"-Carotene Concentration (mcg/dL)"),
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity") +
  scale_color_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity")

ggsave("./plots/meta_log2serumTotal_beta_Carotene_density_AS_plasma.png", p_log2_beta_Carotene_as,
       width = 85, height = 60, units = "mm", dpi = 600)

# log2_Serumcryptoxanthin
t.test(dat.asian[dat.asian$race_ethn_mds_es == "EAS",]$log2_Serumcryptoxanthin, 
       dat.asian[dat.asian$race_ethn_mds_es == "SAS",]$log2_Serumcryptoxanthin, paired = F)

ggplot(dat.asian, aes(x = log2_Serumcryptoxanthin, group = race_ethn_mds_es, fill = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 32),
        legend.text = element_text(size = 32),
        legend.position = "none") +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"),
                    name = "Race & Ethnicity") +
  labs(x = "Log2 Scaled Plasma Cryptoxanthin Concentration (mcg/dL)",
       y = "Density") +
#title = "Scaled Serum Carotenoid Density")
annotate(geom="text", size=8, x=5.2, y=0.425, label="Welch's Two-Samples t-test:
         EAS vs SAS p-value = 0.027")

ggsave("./plots/meta_log2_Serumcryptoxanthin_density_AS.png")

p_log2_cryptoxanthin_as = 
  ggplot(dat.asian, aes(x = log2_Serumcryptoxanthin,
                        color = factor(race_ethn_mds_es),
                        fill  = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  labs(x = expression(Log[2]~"Plasma"~beta*"-Cryptoxanthin Concentration (mcg/dL)"),
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity") +
  scale_color_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity") +
  annotate(geom="text", size=2.5, x=4, y=0.05, label="Welch's Two-Samples t-test:
  EAS vs SAS p-value = 0.027")

ggsave("./plots/meta_log2serumcryptoxanthin_density_AS_plasma.png", p_log2_cryptoxanthin_as,
       width = 85, height = 60, units = "mm", dpi = 600)

# log2_Serumlutein_zeaxanthin
t.test(dat.asian[dat.asian$race_ethn_mds_es == "EAS",]$log2_Serumlutein_zeaxanthin, 
       dat.asian[dat.asian$race_ethn_mds_es == "SAS",]$log2_Serumlutein_zeaxanthin, paired = F)

ggplot(dat.asian, aes(x = log2_Serumlutein_zeaxanthin, group = race_ethn_mds_es, fill = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 32),
        legend.text = element_text(size = 32),
        legend.position = "none") +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"),
                    name = "Race & Ethnicity") +
  labs(x = "Log2 Scaled Plasma Lutein/Zeaxanthin Concentration (mcg/dL)",
       y = "Density") 
  #title = "Scaled Serum Carotenoid Density")
  #annotate(geom="text", size=8, x=5.5, y=0.3, label="Welch's Two-Samples t-test:
   #      EAS vs SAS p-value = 0.02686")

ggsave("./plots/meta_log2_Serumlutein_zeaxanthin_density_AS.png")

p_log2_lutein_zeaxanthin_as = 
  ggplot(dat.asian, aes(x = log2_Serumlutein_zeaxanthin,
                        color = factor(race_ethn_mds_es),
                        fill  = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  labs(x = expression(Log[2]~"Plasma Lutein/Zeaxanthin Concentration (mcg/dL)"),
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity") +
  scale_color_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity")

ggsave("./plots/meta_log2_Serumlutein_zeaxanthin_density_AS_plasma.png", p_log2_lutein_zeaxanthin_as,
       width = 85, height = 60, units = "mm", dpi = 600)

# skincarotenoid
t.test(dat.asian[dat.asian$race_ethn_mds_es == "EAS",]$skincarotenoid, 
       dat.asian[dat.asian$race_ethn_mds_es == "SAS",]$skincarotenoid, paired = F)

ggplot(dat.asian, aes(x = skincarotenoid, group = race_ethn_mds_es, fill = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 32),
        legend.text = element_text(size = 32),
        legend.position = c(0.75, 0.85)) +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"),
                    name = "Race & Ethnicity") +
  labs(x = "Skin Carotenoid Concentration",
       y = "Density") 
#title = "Scaled Serum Carotenoid Density")
#annotate(geom="text", size=8, x=5.5, y=0.3, label="Welch's Two-Samples t-test:
#      EAS vs SAS p-value = 0.02686")

ggsave("./plots/meta_skincarotenoid_density_AS.png")

p_skin_as = 
  ggplot(dat.asian, aes(x = skincarotenoid,
                        color = factor(race_ethn_mds_es),
                        fill  = factor(race_ethn_mds_es))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  labs(x = "Skin Carotenoid Level",
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  scale_fill_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity") +
  scale_color_manual(values = c("#440154FF", "#3B528BFF"), name = "Race & Ethnicity")

ggsave("./plots/meta_skincarotenoid_density_AS_plasma.png", p_skin_as,
       width = 85, height = 60, units = "mm", dpi = 600)
##################################### plot the EAS and SAS phenotype distribution 10-03-2024 ##################
###############################################################################################################
# write files as phenotype input file for heritability testing for each MDS adjusted ancestry group
write.table(dat.EAS[, c("FID", "IID", "log2_serumcarotenoid")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_serumcarotenoid_EAS.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat.EAS[, c("FID", "IID", "log2_Serumalpha_Carotene")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_SerumalphaCarotene_EAS.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat.EAS[, c("FID", "IID", "log2_SerumTotal_beta_Carotene")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_beta_Carotene_EAS.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat.EAS[, c("FID", "IID", "log2_SerumTotal_Lycopene")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_Lycopene_EAS.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat.EAS[, c("FID", "IID", "log2_Serumcryptoxanthin")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_Serumcryptoxanthin_EAS.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat.EAS[, c("FID", "IID", "log2_Serumlutein_zeaxanthin")], 
            "./supporting_files/phenotype_from_Aim1datafile_log2_Serumlutein_zeaxanthin_EAS.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat.EAS[, c("FID", "IID", "skincarotenoid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_EAS.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)


########################################################################################################
# write files as covariates input file
# for model: Skin carotenoid score = 
# bmi + log2(food carotenoid) + race-ethn (depending on the model) + melanin index + hemoglobin index + [genetic variables]
write.table(dat[order(dat$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "race_ethn", "dc_mela_index", "dc_hemo_index")],
            "./supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "dc_mela_index", "dc_hemo_index", "C1", "C2", "C3")],
            "./supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "dc_mela_index", "dc_hemo_index")],
            "./supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

# carotenoid species
# covariates:     FID     IID	 AGE	SEX	    BMI	    RACE_ETHN	foodcarotenoid
# covariates_mds: FID     IID     AGE    SEX     BMI     foodcarotenoid  C1      C2      C3
# covariates:     FID     IID	 AGE	SEX	    BMI	   log2_foodcarotenoid

# log2_foodcarotenoid
write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "race_ethn", "log2_foodcarotenoid")],
            "./supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "log2_foodcarotenoid", "C1", "C2", "C3")],
            "./supporting_files/covariates_mds_v4_log2_foodcarotenoid.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "log2_foodcarotenoid")],
            "./supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

# food_bcar
write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "race_ethn", "log2_food_bcar")],
            "./supporting_files/covariates_from_Aim1datafile_log2_food_bcar.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "log2_food_bcar", "C1", "C2", "C3")],
            "./supporting_files/covariates_mds_v4_log2_food_bcar.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "log2_food_bcar")],
            "./supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_bcar.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)


# food_acar
write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "race_ethn", "log2_food_acar")],
            "./supporting_files/covariates_from_Aim1datafile_log2_food_acar.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "log2_food_acar", "C1", "C2", "C3")],
            "./supporting_files/covariates_mds_v4_log2_food_acar.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "log2_food_acar")],
            "./supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_acar.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)


# food_bcryp_wo_mcg.d
write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "race_ethn", "log2_food_bcryp")],
            "./supporting_files/covariates_from_Aim1datafile_log2_food_bcryp.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "log2_food_bcryp", "C1", "C2", "C3")],
            "./supporting_files/covariates_mds_v4_log2_food_bcryp.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "log2_food_bcryp")],
            "./supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_bcryp.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)


# food_lyco_wo_mcg.d
write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "race_ethn", "log2_food_lyco")],
            "./supporting_files/covariates_from_Aim1datafile_log2_food_lyco.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "log2_food_lyco", "C1", "C2", "C3")],
            "./supporting_files/covariates_mds_v4_log2_food_lyco.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "log2_food_lyco")],
            "./supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_lyco.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)


# food_lut_wo_mcg.d
write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "race_ethn", "log2_food_lut")],
            "./supporting_files/covariates_from_Aim1datafile_log2_food_lut.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "log2_food_lut", "C1", "C2", "C3")],
            "./supporting_files/covariates_mds_v4_log2_food_lut.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat[order(dat$FID),][, c("FID", "IID", "age", "sex_screening", "bmi", "log2_food_lut")],
            "./supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_lut.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)



################################################################################
library(readxl)
res = read_excel("./supporting_files/residualfile.xlsx", na = "0")
names(res)
res$IID = paste0("PA", res$participant_id)
res = merge(res, para[, c("IID", "FID")], by = "IID", all.x = T)

# write residual1 as phenotype file
write.table(res[order(res$FID),][, c("FID", "IID", "residual1")], 
            "./supporting_files/phenotype_from_residualfile_residual1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

################################################################################

################################################################################
################ write the files for individual race_ethn groups ###############

dat1 = dat[dat$race_ethn == c("1"),]
dat2 = dat[dat$race_ethn == c("2"),]
dat3 = dat[dat$race_ethn == c("3"),]
dat4 = dat[dat$race_ethn == c("4"),]

# phenotype
write.table(dat1[order(dat1$FID),][, c("FID", "IID", "skincarotenoid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat2[order(dat2$FID),][, c("FID", "IID", "skincarotenoid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn2.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat3[order(dat3$FID),][, c("FID", "IID", "skincarotenoid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn3.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(dat4[order(dat4$FID),][, c("FID", "IID", "skincarotenoid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn4.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)


# write files as covariates input file
# for model: Skin carotenoid score = 
# bmi + log2(food carotenoid) + race-ethn (depending on the model) + melanin index + hemoglobin index + [genetic variables]
write.table(dat1[order(dat1$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "race_ethn", "dc_mela_index", "dc_hemo_index")],
            "./supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin_race_ethn1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)
write.table(dat2[order(dat2$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "race_ethn", "dc_mela_index", "dc_hemo_index")],
            "./supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin_race_ethn2.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)
write.table(dat3[order(dat3$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "race_ethn", "dc_mela_index", "dc_hemo_index")],
            "./supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin_race_ethn3.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)
write.table(dat4[order(dat4$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "race_ethn", "dc_mela_index", "dc_hemo_index")],
            "./supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin_race_ethn4.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)



write.table(dat1[order(dat1$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "dc_mela_index", "dc_hemo_index", "C1", "C2", "C3")],
            "./supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin_race_ethn1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)
write.table(dat2[order(dat2$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "dc_mela_index", "dc_hemo_index", "C1", "C2", "C3")],
            "./supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin_race_ethn2.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)
write.table(dat3[order(dat3$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "dc_mela_index", "dc_hemo_index", "C1", "C2", "C3")],
            "./supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin_race_ethn3.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)
write.table(dat4[order(dat4$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "dc_mela_index", "dc_hemo_index", "C1", "C2", "C3")],
            "./supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin_race_ethn4.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)



write.table(dat1[order(dat1$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "dc_mela_index", "dc_hemo_index")],
            "./supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin_race_ethn1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)
write.table(dat2[order(dat2$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "dc_mela_index", "dc_hemo_index")],
            "./supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin_race_ethn2.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)
write.table(dat3[order(dat3$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "dc_mela_index", "dc_hemo_index")],
            "./supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin_race_ethn3.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)
write.table(dat4[order(dat4$FID),][, c("FID", "IID", "bmi", "log2_foodcarotenoid", "dc_mela_index", "dc_hemo_index")],
            "./supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin_race_ethn4.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)
################ write the files for individual race_ethn groups ###############
################################################################################










##################################### test distribution of the variables ####################################
# Shapiro-Wilk Test
shapiro.test(dat$serumcarotenoid_mcg.dL)
shapiro.test(dat$skincarotenoid)
shapiro.test(dat$foodcarotenoid)
shapiro.test(dat$Serumalpha_Carotene_mcg.dL)
shapiro.test(dat$SerumTotal_beta_Carotene_mcg.dL)
shapiro.test(dat$SerumTotal_Lycopene_mcg.dL)
shapiro.test(dat$Serumcryptoxanthin_mcg.dL)
shapiro.test(dat$Serumlutein_zeaxanthin_mcg.dL)

shapiro.test(dat$food_bcar_wo_mcg.d)
shapiro.test(dat$food_acar_wo_mcg.d)
shapiro.test(dat$food_bcryp_wo_mcg.d)
shapiro.test(dat$food_lyco_wo_mcg.d)
shapiro.test(dat$food_lut_wo_mcg.d)

shapiro.test(dat$log2_food_bcar)
shapiro.test(dat$log2_food_acar)
shapiro.test(dat$log2_food_bcryp)
shapiro.test(dat$log2_food_lyco)
shapiro.test(dat$log2_food_lut)


# Kolmogorov-Smirnov Test
ks.test(dat$serumcarotenoid_mcg.dL, 'pnorm')
ks.test(dat$skincarotenoid, 'pnorm')
ks.test(dat$foodcarotenoid, 'pnorm')
ks.test(dat$Serumalpha_Carotene_mcg.dL, 'pnorm')
ks.test(dat$SerumTotal_beta_Carotene_mcg.dL, 'pnorm')
ks.test(dat$SerumTotal_Lycopene_mcg.dL, 'pnorm')
ks.test(dat$Serumcryptoxanthin_mcg.dL, 'pnorm')
ks.test(dat$Serumlutein_zeaxanthin_mcg.dL, 'pnorm')

library(ggplot2)
library(ggpubr)
library(moments)
#
pheno = c("log2_serumcarotenoid",
          "log2_skincarotenoid",
          "log2_foodcarotenoid",
          "log2_Serumalpha_Carotene",
          "log2_SerumTotal_beta_Carotene",
          "log2_SerumTotal_Lycopene",
          "log2_Serumcryptoxanthin",
          "log2_Serumlutein_zeaxanthin")
# If the p-value of the test is greater than α = .05, then the data is assumed to be normally distributed.
# Shapiro-Wilk Test
shapiro.test(dat$log2_serumcarotenoid)
shapiro.test(dat$log2_skincarotenoid)
shapiro.test(dat$log2_foodcarotenoid)
shapiro.test(dat$log2_Serumalpha_Carotene)
shapiro.test(dat$log2_SerumTotal_beta_Carotene)
shapiro.test(dat$log2_SerumTotal_Lycopene)
shapiro.test(dat$log2_Serumcryptoxanthin)
shapiro.test(dat$log2_Serumlutein_zeaxanthin)

# Kolmogorov-Smirnov Test
ks.test(dat$log2_serumcarotenoid, 'pnorm')
ks.test(dat$log2_skincarotenoid, 'pnorm')
ks.test(dat$log2_foodcarotenoid, 'pnorm')
ks.test(dat$log2_Serumalpha_Carotene, 'pnorm')
ks.test(dat$log2_SerumTotal_beta_Carotene, 'pnorm')
ks.test(dat$log2_SerumTotal_Lycopene, 'pnorm')
ks.test(dat$log2_Serumcryptoxanthin, 'pnorm')
ks.test(dat$log2_Serumlutein_zeaxanthin, 'pnorm')

# Q-Q plot
qqnorm(dat$log2_serumcarotenoid, main='Normal')
qqline(dat$log2_serumcarotenoid)

qqnorm(dat$log2_skincarotenoid, main='Normal')
qqline(dat$log2_skincarotenoid)

qqnorm(dat$log2_foodcarotenoid, main='Normal')
qqline(dat$log2_foodcarotenoid)

qqnorm(dat$log2_Serumalpha_Carotene, main='Normal')
qqline(dat$log2_Serumalpha_Carotene)

qqnorm(dat$log2_SerumTotal_beta_Carotene, main='Normal')
qqline(dat$log2_SerumTotal_beta_Carotene)

qqnorm(dat$log2_SerumTotal_Lycopene, main='Normal')
qqline(dat$log2_SerumTotal_Lycopene)

qqnorm(dat$log2_Serumcryptoxanthin, main='Normal')
qqline(dat$log2_serumcarotenoid)

qqnorm(dat$log2_Serumlutein_zeaxanthin, main='Normal')
qqline(dat$log2_Serumlutein_zeaxanthin)


pheno = c("log2_serumcarotenoid",
          "log2_skincarotenoid",
          "log2_foodcarotenoid",
          "log2_Serumalpha_Carotene",
          "log2_SerumTotal_beta_Carotene",
          "log2_SerumTotal_Lycopene",
          "log2_Serumcryptoxanthin",
          "log2_Serumlutein_zeaxanthin")

# density
ggdensity(dat, x = "log2_foodcarotenoid", fill = "lightgray") +
  scale_x_continuous(limits = c(10, 18)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5))

ggsave("./plots/v4/Density_log2_foodcarotenoid.png")

ggdensity(dat, x = "log2_serumcarotenoid", fill = "lightgray") +
  #scale_x_continuous(limits = c(5, 9)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5))

ggsave("./plots/v4/Density_log2_serumcarotenoid.png")

ggdensity(dat, x = "log2_skincarotenoid", fill = "lightgray") +
  scale_x_continuous(limits = c(6, 10)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5))

ggsave("./plots/v4/Density_log2_skincarotenoid.png")

ggdensity(dat, x = "log2_Serumalpha_Carotene", fill = "lightgray") +
  scale_x_continuous(limits = c(0, 6)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5))

ggsave("./plots/v4/Density_log2_Serumalpha_Carotene.png")

ggdensity(dat, x = "log2_SerumTotal_beta_Carotene", fill = "lightgray") +
  scale_x_continuous(limits = c(1, 9)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5))

ggsave("./plots/v4/Density_log2_SerumTotal_beta_Carotene.png")

ggdensity(dat, x = "log2_SerumTotal_Lycopene", fill = "lightgray") +
  scale_x_continuous(limits = c(3, 8)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5))

ggsave("./plots/v4/Density_log2_SerumTotal_Lycopene.png")

ggdensity(dat, x = "log2_Serumcryptoxanthin", fill = "lightgray") +
  scale_x_continuous(limits = c(1, 7)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5))

ggsave("./plots/v4/Density_log2_Serumcryptoxanthin.png")

ggdensity(dat, x = "log2_Serumlutein_zeaxanthin", fill = "lightgray") +
  scale_x_continuous(limits = c(2, 7)) +
  stat_overlay_normal_density(color = "red", linetype = "dashed") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5))

ggsave("./plots/v4/Density_log2_Serumlutein_zeaxanthin.png")

# histogram
ggplot(dat, aes(log2_foodcarotenoid)) +
  geom_histogram(bins = 50, color = "black", fill = "grey") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5))

ggsave("./plots/v4/Distribution_log2_serumcarotenoid.png")
ggsave("./plots/v4/Distribution_log2_skincarotenoid.png")
ggsave("./plots/v4/Distribution_log2_foodcarotenoid.png")
ggsave("./plots/v4/Distribution_log2_Serumalpha_Carotene.png")
ggsave("./plots/v4/Distribution_log2_SerumTotal_beta_Carotene.png")
ggsave("./plots/v4/Distribution_log2_SerumTotal_Lycopene.png")
ggsave("./plots/v4/Distribution_log2_Serumcryptoxanthin.png")
ggsave("./plots/v4/Distribution_log2_Serumlutein_zeaxanthin.png")



################################################################################
list.files("./supporting_files", pattern = "xlsx", all.files = T)

library(readxl)
library(ggplot2)

res = read_excel("./supporting_files/residualfile.xlsx")
head(res)
names(res)
dim(res)

##########
# Shapiro-Wilk Test
shapiro.test(res$residual1)
shapiro.test(log2(res$residual1))

# Kolmogorov-Smirnov Test
ks.test(res$residual1, 'pnorm')
ks.test(log2(res$residual1), 'pnorm')


ggplot(res, aes(residual1)) +
  geom_histogram(bins = 50, color = "black", fill = "light grey") +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "none") +
  scale_fill_brewer() +
  labs(x = "residual8",
       y = "Count",
       title = "residual8 Distribution")

ggsave("./plots/residualfile_residual8_hist.png")
##########


res$IID = paste0("PA", res$participant_id)
res$FID = res$IID

write.table(res[, c("FID", "IID", "residual1")], 
            "./supporting_files/phenotype_from_residualfile_residual1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)
