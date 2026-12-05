## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
setwd(CAROT_WORKDIR)
workdir = getwd()

list.files("./results", pattern = "curated.sig.xlsx", all.files = T)

library(readxl)

pdata = read_excel("./results/Merged_MIS_TOPMed_Rsq03_SNPClean_SampleClean_skincarotenoids_curated.sig.xlsx",
                   sheet = "Merged_MIS_Rsq03_SNPClean_PLINK")
gdata = read_excel("./results/Merged_MIS_TOPMed_Rsq03_SNPClean_SampleClean_skincarotenoids_curated.sig.xlsx",
                   sheet = "Merged_MIS_Rsq03_GEMMA")
names(pdata)
names(gdata)

pdata.sig = pdata[(pdata$P < 5 * 10e-8),]
gdata.sig = gdata[(gdata$p_wald < 5 * 10e-8 | gdata$p_lrt < 5 * 10e-8 | gdata$p_score < 5 * 10e-8),]

library(ggplot2)
#
ggplot(pdata.sig, aes(CHR, BETA)) +
  geom_point(aes(col=cov), size = 3) +
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_brewer() +
  labs(x = "chromosome",
       y = "PLINK BETA") +
  facet_wrap(~cov)

#ggsave("./plots/EffectSize_MIS_skincarotenoids_plink_chr_cov.png")

#
ggplot(gdata.sig, aes(chr, beta)) +
  geom_point(aes(col=cov), size = 3) +
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_brewer() +
  labs(x = "chromosome",
       y = "GEMMA BETA") +
  facet_wrap(~cov)

#ggsave("./plots/EffectSize_MIS_skincarotenoids_gemma_chr_cov.png")

#
ggplot(gdata.sig, aes(af, beta)) +
  geom_point(aes(col=cov), size = 3) +
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_brewer() +
  labs(x = "AF",
       y = "GEMMA BETA") +
  facet_wrap(~cov)

#ggsave("./plots/EffectSize_MIS_skincarotenoids_gemma_AF_cov.png")

################################################################################
#### plot the beta from different race_ethn groups
list.files("./imputation/plinkout", pattern = "curated", all.files = T)

# read the association results
pdata.r1 = read.table("./imputation/plinkout/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.race_ethn1.PLINK.var.curated.txt",
                      header = T)
pdata.r2 = read.table("./imputation/plinkout/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.race_ethn2.PLINK.var.curated.txt",
                      header = T)
pdata.r3 = read.table("./imputation/plinkout/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.race_ethn3.PLINK.var.curated.txt",
                      header = T)
pdata.r4 = read.table("./imputation/plinkout/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.race_ethn4.PLINK.var.curated.txt",
                      header = T)

# read the allele frequency results
pfreq.r1 = read.table("./imputation/plinkout/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn1.PLINK.var.curated.frq.txt",
                      header = T)
pfreq.r2 = read.table("./imputation/plinkout/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn2.PLINK.var.curated.frq.txt",
                      header = T)
pfreq.r3 = read.table("./imputation/plinkout/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn3.PLINK.var.curated.frq.txt",
                      header = T)
pfreq.r4 = read.table("./imputation/plinkout/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn4.PLINK.var.curated.frq.txt",
                      header = T)

# merge the allele frequency data into the association data
pdata.r1 = merge(pdata.r1, pfreq.r1, by = "SNP", all = T)
pdata.r2 = merge(pdata.r2, pfreq.r2, by = "SNP", all = T)
pdata.r3 = merge(pdata.r3, pfreq.r3, by = "SNP", all = T)
pdata.r4 = merge(pdata.r4, pfreq.r4, by = "SNP", all = T)


# merge the 4 data frames
df_list = list(pdata.r1, pdata.r2, pdata.r3, pdata.r4)
pdata.r = Reduce(function(x, y) merge(x, y, all=TRUE), df_list)
# pdata.r = do.call("cbind", df_list)

# merge the whole cohort allele frequency data
pfreq = read.table("./imputation/plinkout/Merged_MIS_Rsq03_SNPClean_SampleClean.PLINK.var.curated.frq.txt",
                   header = T)
pdata.r = merge(pdata.r, pfreq, by = "SNP", all = T)
pdata.r$SNP = paste0("chr", pdata.r$SNP)

names(pdata.r) = c("SNP", "CHR.x", "BP", "A1.x", "TEST", "NMISS", "BETA", "SE", "L95",      
                   "U95", "STAT", "P", "pheno", "race", "cov", "CHR.y", "A1.y", "A2.x",      
                   "MAF.race_ethn", "NCHROBS.race_ethn", "CHR",  "A1", "A2.y", "MAF.cohort", "NCHROBS.cohort")

# merge the 1KG allele frequency acquired from the SNPnexus
library(readxl)
data.nexus = read_excel("./results/Merged_MIS_TOPMed_Rsq03_SNPClean_SampleClean_skincarotenoids_curated.sig.xlsx", 
                        sheet = "SNPnexus")

pdata.r = merge(pdata.r, data.nexus, by = "SNP")
names(pdata.r) = c("SNP", "CHR.x", "BP", "A1.x", "TEST", 
                   "NMISS", "BETA", "SE", "L95", "U95", 
                   "STAT", "P", "pheno", "race", "cov", 
                   "CHR.y", "A1.y", "A2.x", "AF.race_ethn", "NCHROBS.race_ethn",
                   "CHR", "A1", "A2.y", "MAF.cohort", "NCHROBS.cohort", 
                   "VariationID", "Chromosome", "Position", "dbSNP", "REFAllele", 
                   "ALTAllele", "MinorAllele", "AFRFrequency", "AMRFrequency", "EASFrequency", 
                   "EURFrequency", "SASFrequency")

# add the race_ethnn group information
library(dplyr)
# pdata.r = pdata.r %>% mutate(Race_Ethnicity = ifelse(pdata.r$race == c("race_ethn1"), "1-Non-Hispanic Black", 
#                                                      ifelse(pdata.r$race == c("race_ethn2"), "2-Asian",
#                                                             ifelse(pdata.r$race == c("race_ethn3"), "3-Non-Hispanic White", "4-Hispanic"))))
# 
# pdata.r = pdata.r %>% mutate(RaceEthnicity = ifelse(pdata.r$race == c("race_ethn1"), "Non-Hispanic Black", 
#                                                     ifelse(pdata.r$race == c("race_ethn2"), "Asian", 
#                                                            ifelse(pdata.r$race == c("race_ethn3"), "Non-Hispanic White", "Hispanic"))))

pdata.r$Race_Ethnicity <- case_when(pdata.r$race == "race_ethn1" ~ "1-Non-Hispanic Black",
                                    pdata.r$race == "race_ethn2" ~ "2-Asian",
                                    pdata.r$race == "race_ethn3" ~ "3-Non-Hispanic White",
                                    pdata.r$race == "race_ethn4" ~ "4-Hispanic")

pdata.r$RaceEthnicity <- case_when(pdata.r$race == "race_ethn1" ~ "Non-Hispanic Black",
                                  pdata.r$race == "race_ethn2" ~ "Asian",
                                  pdata.r$race == "race_ethn3" ~ "Non-Hispanic White",
                                  pdata.r$race == "race_ethn4" ~ "Hispanic")
  

# Remove rows with NA's and dulicated rows
#pdata.r <- pdata.r[!is.na(pdata.r$AF.race_ethn), ]
pdata.r = na.omit(pdata.r)
pdata.r = subset(pdata.r, !duplicated(pdata.r))

# 
pdata.r.covar2 = pdata.r[(pdata.r$cov == "covar2"),]

pdata.r.covar2 = pdata.r.covar2[order(pdata.r.covar2$CHR),]

level_order = pdata.r.covar2$SNP
pdata.r.covar2$SNP = factor(pdata.r.covar2$SNP, level = level_order)

# write.table(pdata.r.covar2[,c("dbSNP", "AF.race_ethn", "BETA")], 
#             "./results/Merged_MIS_Rsq03_SNPClean_SampleClean.PLINK.var.curated.freq.beta.txt",
#             sep = "\t", quote = F, row.names = F, col.names = T)

library(ggplot2)
# beta - SNP location
ggplot(pdata.r.covar2, aes(SNP, BETA)) +
  geom_point(aes(col=Race_Ethnicity), size = 3) +
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 10, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_brewer() +
  labs(x = "SNP",
       y = "PLINK BETA")

#ggsave("./plots/EffectSize_MIS_skincarotenoids_plink_chr_covar2.png")

# AF.race_ethn - SNP location
pdata.r.covar2 = pdata.r.covar2 %>% arrange(CHR)

ggplot(pdata.r.covar2, aes(x = factor(SNP, levels = unique(SNP)), y = AF.race_ethn, fill = RaceEthnicity)) +
  geom_point(size = 4, shape = 23, alpha = 0.8) +
  theme_classic() +
  theme(text = element_text(size = 24),
        axis.text.x = element_text(size = 10, angle = 90),
        axis.text.y = element_text(size = 18),
        plot.title = element_text(size = 28, hjust = 1.5),
        legend.position = "top") +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "",
       y = "Allele Frequency")

#ggsave("./plots/MIS_skincarotenoids_plink_chr_AFrace_ethn.png")

# beta - AF.race_ethn
ggplot(pdata.r.covar2, aes(AF.race_ethn, BETA)) +
  geom_point(aes(col=RaceEthnicity), size = 3) +
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_brewer() +
  labs(x = "AF.race_ethn",
       y = "PLINK BETA") + 
  facet_wrap(~RaceEthnicity)

#ggsave("./plots/EffectSize_MIS_skincarotenoids_plink_covar2_AFrace_ethn_facet.png")

# MAF.cohort - beta
ggplot(pdata.r.covar2, aes(MAF.cohort, BETA)) +
  geom_point(aes(col=Race_Ethnicity), size = 3) +
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_brewer() +
  labs(x = "MAF.cohort",
       y = "PLINK BETA") + 
  facet_wrap(~Race_Ethnicity)

#ggsave("./plots/EffectSize_MIS_skincarotenoids_plink_covar2_MAFcohort_facet.png")

# AF.race_ethn - BETA
ggplot(pdata.r.covar2, aes(AF.race_ethn, BETA)) +
  geom_point(aes(col=Race_Ethnicity), size = 3) +
  geom_smooth(method = "lm", se = FALSE) +
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_brewer() +
  labs(x = "AF.race_ethn",
       y = "PLINK BETA") + 
  facet_wrap(~Race_Ethnicity)

#ggsave("./plots/EffectSize_MIS_skincarotenoids_plink_covar2_AF.race_ethn_facet.png")

# AF.race_ethn and MAF.cohort
ggplot(pdata.r.covar2, aes(MAF.cohort, AF.race_ethn)) +
  geom_point(aes(col=Race_Ethnicity), size = 3) +
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_brewer() +
  labs(x = "MAF.cohort",
       y = "AF.race_ethn") + 
  facet_wrap(~Race_Ethnicity)

#ggsave("./plots/MIS_skincarotenoids_plink_covar2_MAFcohort_AFrace_ethn_facet.png")

# Race_Ethnicity and AF.race_ethn
ggplot(pdata.r.covar2, aes(Race_Ethnicity, AF.race_ethn)) +
  geom_violin(aes(fill = Race_Ethnicity), width = 0.5) +
  geom_boxplot(width=0.05, notch = F) + 
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text.x = element_text(size = 20, angle = 15, hjust = 1),
        axis.text.y = element_text(size = 20, angle = 0, hjust = 1),
        legend.position = "bottom") +
  # scale_fill_brewer() +
  labs(x = "Race_Ethnicity",
       y = "AF.race_ethn") 
  
#ggsave("./plots/MIS_skincarotenoids_plink_covar2_Race_Ethnicity_AFrace_ethn.png")

# Race_Ethnicity and BETA
ggplot(pdata.r.covar2, aes(Race_Ethnicity, BETA)) +
  geom_violin(aes(fill = Race_Ethnicity), width = 0.5) +
  geom_boxplot(width=0.05, notch = F) + 
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text.x = element_text(size = 20, angle = 15, hjust = 1),
        axis.text.y = element_text(size = 20, angle = 0, hjust = 1),
        legend.position = "bottom") +
# scale_fill_brewer() +
  labs(x = "Race_Ethnicity",
       y = "BETA") 

#ggsave("./plots/MIS_skincarotenoids_plink_covar2_Race_Ethnicity_BETA.png")


#
names(pdata.r.covar2)
table(pdata.r.covar2$Race_Ethnicity)

# Effect size of white - non-white
ggplot(pdata.r.covar2, aes(EURFrequency, AMRFrequency)) +
  geom_point(size = 3) +
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text.x = element_text(size = 20, angle = 15, hjust = 1),
        axis.text.y = element_text(size = 10, angle = 0, hjust = 1),
        legend.position = "bottom") +
  # scale_fill_brewer() +
  labs(x = "EUR Frequency",
       y = "AMR Frequency") 

#ggsave("./plots/MIS_skincarotenoids_plink_covar2_freq_EUR_AMR.png")

library(reshape2)
# Effect size of white - non-white
pdata.r.covar2.wide = dcast(pdata.r.covar2, 
                            SNP ~ race,
                            value.var = "BETA")
names(pdata.r.covar2.wide)

ggplot(pdata.r.covar2.wide, aes(race_ethn3, race_ethn1)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE) +
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text.x = element_text(size = 20, angle = 15, hjust = 1),
        axis.text.y = element_text(size = 10, angle = 0, hjust = 1),
        legend.position = "bottom") +
  # scale_fill_brewer() +
  labs(x = "Non-Hispanic White or Caucasian BETA",
       y = "Non-Hispanic Black or African American BETA") 

#ggsave("./plots/MIS_skincarotenoids_plink_covar2_beta_race3_race1.png")

# Effect size of white - non-white
pdata.r.covar2.wideAF = dcast(pdata.r.covar2, 
                            SNP ~ race,
                            value.var = "AF.race_ethn")

ggplot(pdata.r.covar2.wideAF, aes(race_ethn3, race_ethn1)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE) +
  theme_light() +
  theme(text = element_text(size = 20),
        axis.text.x = element_text(size = 20, angle = 15, hjust = 1),
        axis.text.y = element_text(size = 10, angle = 0, hjust = 1),
        legend.position = "bottom") +
  # scale_fill_brewer() +
  labs(x = "Non-Hispanic White AF",
       y = "Black AF") 

#ggsave("./plots/MIS_skincarotenoids_plink_covar2_AF_race3_race4.png")



################################# plot for skin and plasma discordance paper #############################
base_theme_nc <- theme_classic() +
  theme(text = element_text(family = "Helvetica", size = 8),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 7, color = "black"),
        plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
        legend.position = c(0.15, 0.88),
        #legend.justification = c("right", "top"),
        legend.direction = "horizontal",
        legend.key.size = unit(2, "mm"),
        legend.spacing.y = unit(2, "mm"),
        legend.text = element_text(size = 9),
        legend.title = element_text(size = 9),
        legend.background = element_rect(fill = NA, color = NA),
        legend.box.background = element_rect(fill = NA, color = NA),
        plot.margin = margin(t = 4, r = 6, b = 4, l = 6, unit = "pt"),
        panel.border = element_blank())

# AF.race_ethn - SNP location
pdata.r.covar2 = pdata.r.covar2 %>% arrange(CHR)

p_af_snp =  
ggplot(pdata.r.covar2, 
       aes(x = factor(SNP, levels = unique(SNP)), y = AF.race_ethn, fill = RaceEthnicity)) +
  geom_point(size = 1, shape = 23, alpha = 0.85, color = "black") +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  labs(x = "", y = "Allele Frequency") +
  base_theme_nc +
  theme(text = element_text(size = 6),
        axis.text.x = element_text(size = 4, angle = 90, vjust = 0.5, hjust = 1),
        axis.text.y = element_text(size = 6),
        legend.position = "top",
        legend.direction = "horizontal")

ggsave("./plots_skin/MIS_skincarotenoids_plink_chr_AFrace_ethn.png", p_af_snp,
       width = 170, height = 70, units = "mm", dpi = 600)


# BETA correlation/# Effect size of white - non-white
test <- cor.test(pdata.r.covar2.wide$race_ethn3,
                 pdata.r.covar2.wide$race_ethn1,
                 use = "complete.obs")
r  = test$estimate
p  = test$p.value
ci = test$conf.int
n  = sum(complete.cases(pdata.r.covar2.wide$race_ethn3,
                         pdata.r.covar2.wide$race_ethn1))
  
label_text <- paste0("r = ", round(r, 3),
                     "\n95% CI: [", round(ci[1], 2), ", ", round(ci[2], 2), "]",
                     "\np = ", format.pval(p, digits = 2, eps = 1e-3),
                     "\nn = ", n)
    
p_beta_31 =
ggplot(pdata.r.covar2.wide, aes(race_ethn3, race_ethn1)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
  geom_smooth(method = "lm", se = FALSE, color = "blue", linewidth = 0.8) +
  base_theme_nc +
  labs(x = "Effect size (Non-Hispanic White)",
       y = "Effect size (Non-Hispanic Black)") +
  annotate("text", x = 0.02, y = -0.2,
           label = label_text, hjust = 0, vjust = 1)

ggsave("./plots_skin/MIS_skincarotenoids_plink_beta_31.png", p_beta_31,
       width = 85, height = 60, units = "mm", dpi = 600)

#
test <- cor.test(pdata.r.covar2.wide$race_ethn3,
                 pdata.r.covar2.wide$race_ethn2,
                 use = "complete.obs")
r  = test$estimate
p  = test$p.value
ci = test$conf.int
n  = sum(complete.cases(pdata.r.covar2.wide$race_ethn3,
                        pdata.r.covar2.wide$race_ethn2))

label_text <- paste0("r = ", round(r, 3),
                     "\n95% CI: [", round(ci[1], 2), ", ", round(ci[2], 2), "]",
                     "\np = ", format.pval(p, digits = 2, eps = 1e-3),
                     "\nn = ", n)

p_beta_32 =
  ggplot(pdata.r.covar2.wide, aes(race_ethn3, race_ethn2)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
  geom_smooth(method = "lm", se = FALSE, color = "blue", linewidth = 0.8) +
  base_theme_nc +
  labs(x = "Effect size (Non-Hispanic White)",
       y = "Effect size (Asian)") +
  annotate("text", x = 0.02, y = -0.1,
           label = label_text, hjust = 0, vjust = 1)

ggsave("./plots_skin/MIS_skincarotenoids_plink_beta_32.png", p_beta_32,
       width = 85, height = 60, units = "mm", dpi = 600)


#
test <- cor.test(pdata.r.covar2.wide$race_ethn3,
                 pdata.r.covar2.wide$race_ethn4,
                 use = "complete.obs")
r  = test$estimate
p  = test$p.value
ci = test$conf.int
n  = sum(complete.cases(pdata.r.covar2.wide$race_ethn3,
                        pdata.r.covar2.wide$race_ethn4))

label_text <- paste0("r = ", round(r, 3),
                     "\n95% CI: [", round(ci[1], 2), ", ", round(ci[2], 2), "]",
                     "\np = ", format.pval(p, digits = 2, eps = 1e-3),
                     "\nn = ", n)

p_beta_34 =
  ggplot(pdata.r.covar2.wide, aes(race_ethn3, race_ethn4)) +
  geom_point(size = 2, alpha = 0.8) +
  geom_abline(slope = 1, intercept = 0, linetype = 2, color = "grey50") +
  geom_smooth(method = "lm", se = FALSE, color = "blue", linewidth = 0.8) +
  base_theme_nc +
  labs(x = "Effect size (Non-Hispanic White)",
       y = "Effect size (Hispanic)") +
  annotate("text", x = 0.02, y = -0.25,
           label = label_text, hjust = 0, vjust = 1)

ggsave("./plots_skin/MIS_skincarotenoids_plink_beta_34.png", p_beta_34,
       width = 85, height = 60, units = "mm", dpi = 600)

