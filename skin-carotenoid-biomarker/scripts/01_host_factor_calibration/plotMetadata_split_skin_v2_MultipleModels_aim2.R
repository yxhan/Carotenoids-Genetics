## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# metadata
setwd(CAROT_WORKDIR)
workdir = getwd()

list.files("./", all.files = T)

library(readxl)
library(dplyr)
library(tibble)
library(ggplot2)
library(tidyverse)

meta2 = read_excel("./supporting_files/VeggieMeterAim2_Data-10.10.2022.xlsx", sheet = "VeggieMeterAim2-GeneticsOfCarot")
names(meta2)
head(meta2)
dim(meta2)
table(meta2$redcap_event_name)

meta2.base = meta2[meta2$redcap_event_name == "baseline_study_vis_arm_1",]
meta2.test = meta2[meta2$redcap_event_name != "baseline_study_vis_arm_1",]

############### fill the meta2.test missing values by matching them with the record_id in meta2.base
# Create an empty data frame to store the results
df.matched = data.frame()

# Iterate through meta2.test
for (i in 1:length(meta2.test$record_id)) {
  df.test = meta2.test[i,]
  # Find matching record_id in meta2.base
  match_idx = which(meta2.base$record_id == df.test$record_id)
  
  if (length(match_idx) > 0) {
    # If there's a match, update the columns
    df.test$screener2_pptid = meta2.base$screener2_pptid[match_idx]
    df.test$screener2_site = meta2.base$screener2_site[match_idx]
    df.test$track_tx_group = meta2.base$track_tx_group[match_idx]
    df.test$screener2_sex = meta2.base$screener2_sex[match_idx]
    df.test$screener2_age = meta2.base$screener2_age[match_idx]
    df.test$screener2_race = meta2.base$screener2_race[match_idx]
    
    # Add the updated row to the matched_data data frame
    df.matched = rbind(df.matched, df.test)
  }
}

# complete dataset
meta2.filled = rbind(meta2.base, df.matched) %>% arrange(record_id)
meta2.filled$participantid = meta2.filled$screener2_pptid
meta2.filled$screener2_pptid = paste0("PA", meta2.filled$screener2_pptid)

########### add columns for matching the phenotype/measurement with aim1 study
meta2.filled$Total_serumCarotenoid = meta2.filled[["trans-Lutein"]] + meta2.filled[["trans-Zeaxanthin"]] +  
  meta2.filled[["beta-Cryptoxanthin"]] + 
  meta2.filled[["Total Lycopene"]] + 
  meta2.filled[["alpha-Carotene"]] +  
  meta2.filled[["Total beta-Carotene"]]

meta2.filled$Serumlutein_zeaxanthin = meta2.filled[["trans-Lutein"]] + meta2.filled[["trans-Zeaxanthin"]]

# species fraction
meta2.filled$frac_lycopene = meta2.filled[["Total Lycopene"]] / meta2.filled$Total_serumCarotenoid
meta2.filled$frac_beta = meta2.filled[["Total beta-Carotene"]] / meta2.filled$Total_serumCarotenoid
meta2.filled$frac_alpha = meta2.filled[["alpha-Carotene"]] / meta2.filled$Total_serumCarotenoid
meta2.filled$frac_lutein = meta2.filled$Serumlutein_zeaxanthin / meta2.filled$Total_serumCarotenoid
meta2.filled$frac_cryptoxanthin = meta2.filled[["beta-Cryptoxanthin"]] / meta2.filled$Total_serumCarotenoid

########### add columns for average Melanin and average Hemoglobin from the 3 measurements for each time point
meta2.filled$dc2_avg_mi = rowMeans(meta2.filled[, c("dc2_arm_mi1", "dc2_arm_mi2", "dc2_arm_mi3")])
meta2.filled$dc2_avg_hi = rowMeans(meta2.filled[, c("dc2_arm_hi1", "dc2_arm_hi2", "dc2_arm_hi3")])

# log2 transpose
meta2.filled$log2_Serumalpha_Carotene = log2(meta2.filled[["alpha-Carotene"]])
meta2.filled$log2_serumcarotenoid = log2(meta2.filled$Total_serumCarotenoid)
meta2.filled$log2_Serumcryptoxanthin = log2(meta2.filled[["beta-Cryptoxanthin"]])
meta2.filled$log2_Serumlutein_zeaxanthin = log2(meta2.filled$Serumlutein_zeaxanthin)
meta2.filled$log2_SerumTotal_beta_Carotene = log2(meta2.filled[["Total beta-Carotene"]])
meta2.filled$log2_SerumTotal_Lycopene = log2(meta2.filled[["Total Lycopene"]])

# race/ethnicity
meta2.filled$screener2_race = factor(meta2.filled$screener2_race)
meta2.filled$screener2_sex = factor(meta2.filled$screener2_sex)

#c("1-Non-Hispanic Black", "2-Asian", "3-Non-Hispanic White", "4-Hispanic")
meta2.filled$Race_Ethnicity = c("1-Non-Hispanic Black")
meta2.filled[meta2.filled$screener2_race == 2,]$Race_Ethnicity = c("2-Asian")
meta2.filled[meta2.filled$screener2_race == 3,]$Race_Ethnicity = c("3-Non-Hispanic White")
meta2.filled[meta2.filled$screener2_race == 4,]$Race_Ethnicity = c("4-Hispanic")

table(meta2.filled$Race_Ethnicity)
meta2.filled$Race_Ethnicity = factor(meta2.filled$Race_Ethnicity)

meta2.filled$RaceEthnicity = c("Non-Hispanic Black")
meta2.filled[meta2.filled$screener2_race == 2,]$RaceEthnicity = c("Asian")
meta2.filled[meta2.filled$screener2_race == 3,]$RaceEthnicity = c("Non-Hispanic White")
meta2.filled[meta2.filled$screener2_race == 4,]$RaceEthnicity = c("Hispanic")

table(meta2.filled$RaceEthnicity)
meta2.filled$RaceEthnicity = factor(meta2.filled$RaceEthnicity)


############ combine the food intake data from foodcarotenoids_aim2.xlsx to baseline data, and write the phenotype and covariate files for association study
fvaim2 = read_excel("./supporting_files/foodcarotenoids_aim2.xlsx")
fvaim2$screener2_pptid = paste0("PA", fvaim2$participantid)

dat2 = merge(meta2.filled[(meta2.filled$redcap_event_name == "baseline_study_vis_arm_1"),], fvaim2, by = "screener2_pptid")

# get the PCA component/cluster values
mds2 = read.table("./PLINK_output_aim2/CarotenoidsGWAS_A2_SNPClean_SampleClean_MDS.mds", header = T)

dat2 = merge(dat2, mds2[, c("FID", "IID", "C1", "C2", "C3")], by.x = "screener2_pptid", by.y = "IID", all.y = T)
dat2$IID = dat2$screener2_pptid

# log2 transpose
dat2$log2_foodcarotenoid = log2(dat2$food_carotenoid)
dat2$log2_food_bcar = log2(dat2[["Beta_carotene__mcg_"]])
dat2$log2_food_acar = log2(dat2[["Alpha_carotene__mcg_"]])
dat2$log2_food_bcryp = log2(dat2[["Beta_cryptoxanthin__mcg_"]])
dat2$log2_food_lyco = log2(dat2[["Lycopene__mcg_"]])
dat2$log2_food_lut = log2(dat2[["Lutein___zeaxanthin__mcg_"]])

table(dat2$RaceEthnicity)

################################## get the aim2-only participants list by excluding IDs from aim1_in_aim2 list
aim1_in_aim2 = read_excel("./supporting_files/Aim 1 Participants in Aim 2.xlsx", sheet = "Aim 1 Participants in Aim 2")
aim1_in_aim2 = aim1_in_aim2[order(aim1_in_aim2$`Participant ID`),]
names(aim1_in_aim2)

# exclude participants of aim1_in_aim2 from aim2 list
dat2_aim2 = dat2 %>% filter(!participantid.x %in% aim1_in_aim2$`Participant ID`)
dat2_aim2 = dat2_aim2[order(dat2_aim2$FID),]
dim(dat2_aim2)


# inspect which variables are causing dropped rows
names(dat2_aim2)
vars_total <- c("dc2_avg_vm", "log2_serumcarotenoid", "screener2_age", "screener2_sex",
                "screener2_race", "dc2_avg_bmi3", "Total_Cholesterol",
                "dc2_avg_mi", "dc2_avg_hi")

# colSums(is.na(dat2_aim2[, vars_total]))
dat2_aim2 = dat2_aim2[complete.cases(dat2_aim2[, vars_total]), ]
dim(dat2_aim2)

# rename for reuse the models from cohort 1
library(dplyr)
dat2_aim2 <- dat2_aim2 %>% rename(skincarotenoid   = dc2_avg_vm,
                                  log2_serum_total = log2_serumcarotenoid,
                                  age              = screener2_age,
                                  sex_screening     = screener2_sex,
                                  race_ethn        = screener2_race,
                                  bmi              = dc2_avg_bmi3,
                                  Total_Cholesterol = Total_Cholesterol, 
                                  dc_mela_index    = dc2_avg_mi,
                                  dc_hemo_index    = dc2_avg_hi)
  
# write files as model testing input file - phenotype
write.table(dat2_aim2,
            "./supporting_files/phenotype_Aim2only_all.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

################################################## published models in 2022 and 2023 papers ##################################################
# field-based model
model_field <- lm(skincarotenoid ~ log2_serum_total + age + sex_screening + race_ethn + bmi ,
                  data = dat2_aim2)

# research-based model
model_research <- lm(skincarotenoid ~ log2_serum_total + 
                       age + sex_screening + race_ethn + bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index,
                     data = dat2_aim2)

anova(model_field, model_research)

# test whether the slope differs by race/ethnicity in the research-based model
model_int <- lm(skincarotenoid ~ log2_serum_total * race_ethn + 
                  age + sex_screening + bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index,
                data = dat2_aim2)

anova(model_research, model_int)

# test site
dat2_aim2$site <- factor(dat2_aim2$screener2_site.x)
model_research_site <- lm(skincarotenoid ~ log2_serum_total + 
                       age + sex_screening + race_ethn + bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index 
                       + site,
                     data = dat2_aim2)

anova(model_research, model_research_site)

drop1(model_research_site, test = "F")
anova(model_research, model_research_site)

# composition model
model_comp_lycopene <- lm(skincarotenoid ~ log2_serum_total + frac_lycopene + 
                            age + sex_screening + race_ethn + 
                            bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index, 
                          data = dat2_aim2)

model_comp_beta <- lm(skincarotenoid ~ log2_serum_total + frac_beta +                             
                        age + sex_screening + race_ethn + 
                        bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index, 
                      data = dat2_aim2)

model_comp_alpha <- lm(skincarotenoid ~ log2_serum_total + frac_alpha +                             
                         age + sex_screening + race_ethn + 
                         bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index, 
                       data = dat2_aim2)

model_comp_lutein <- lm(skincarotenoid ~ log2_serum_total + frac_lutein +                             
                          age + sex_screening + race_ethn + 
                          bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index, 
                        data = dat2_aim2)

model_comp_crypto <- lm(skincarotenoid ~ log2_serum_total + frac_cryptoxanthin +                             
                          age + sex_screening + race_ethn + 
                          bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index, 
                        data = dat2_aim2)

# compare
mods <- list(research = model_research,
             lycopene = model_comp_lycopene,
             beta = model_comp_beta,
             alpha = model_comp_alpha,
             lutein = model_comp_lutein,
             crypto = model_comp_crypto)

sapply(mods, \(m) summary(m)$r.squared)
sapply(mods, \(m) summary(m)$adj.r.squared)
sapply(mods, AIC)

anova(model_research, model_comp_lycopene)
anova(model_research, model_comp_beta)
anova(model_research, model_comp_alpha)
anova(model_research, model_comp_lutein)
anova(model_research, model_comp_crypto)
################################################## published models in 2022 and 2023 papers ##################################################
################################################## models for the discordance study ##################################################
# baseline model
model_basic <- lm(skincarotenoid ~ log2_serum_total,
                  data = dat2_aim2)

# basic composition model
model_basic_lycopene <- lm(skincarotenoid ~ log2_serum_total + frac_lycopene, 
                           data = dat2_aim2)

model_basic_beta <- lm(skincarotenoid ~ log2_serum_total + frac_beta, 
                       data = dat2_aim2)

model_basic_alpha <- lm(skincarotenoid ~ log2_serum_total + frac_alpha, 
                        data = dat2_aim2)

model_basic_lutein <- lm(skincarotenoid ~ log2_serum_total + frac_lutein, 
                         data = dat2_aim2)

model_basic_crypto <- lm(skincarotenoid ~ log2_serum_total + frac_cryptoxanthin, 
                         data = dat2_aim2)

# compare
basic_mods <- list(basic = model_basic,
                   basic_lycopene = model_basic_lycopene,
                   basic_beta = model_basic_beta,
                   basic_alpha = model_basic_alpha,
                   basic_lutein = model_basic_lutein,
                   basic_crypto = model_basic_crypto)

sapply(basic_mods, \(m) summary(m)$r.squared)
sapply(basic_mods, \(m) summary(m)$adj.r.squared)
sapply(basic_mods, AIC)

anova(model_basic, model_basic_lycopene)
anova(model_basic, model_basic_beta)
anova(model_basic, model_basic_alpha)
anova(model_basic, model_basic_lutein)
anova(model_basic, model_basic_crypto)

##################################################  Plotting ################################################## 
library(ggplot2)
library(dplyr)
library(tidyr)
library(viridis)
library(grid)
library(patchwork)

base_theme_nc <- theme_classic() +
  theme(text = element_text(family = "Helvetica", size = 8),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 7, color = "black"),
        plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
        legend.position = c(0.2, 0.85),
        #legend.justification = c("right", "top"),
        legend.direction = "vertical",
        legend.key.size = unit(1, "mm"),
        legend.spacing.y = unit(1, "mm"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7),
        legend.background = element_rect(fill = NA, color = NA),
        legend.box.background = element_rect(fill = NA, color = NA),
        plot.margin = margin(t = 4, r = 6, b = 4, l = 6, unit = "pt"),
        panel.border = element_blank())

################################## skin vs plasma
p1 =
  ggplot(dat2_aim2, aes(x = log2_serum_total, y = skincarotenoid)) +
  geom_point(aes(color = RaceEthnicity), size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6, fill = "grey80") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  base_theme_nc +
  annotate("text", hjust = 0, vjust = 1, size = 2.5, x = 7.5, y = 150,
           label = paste0("Adjusted R² = ", sprintf("%.3f", summary(model_research)$adj.r.squared), "\nP < 2.2e-16")) +
  labs(x = expression(Log[2]~"Plasma Carotenoid Concentration (mcg/dL)"),
       y = "Skin Carotenoids Score")

ggsave("./plots_skin/cohort2_only_meta_skin_plasma_total.png", p1,
       width = 85, height = 60, units = "mm", dpi = 600)

# skin vs plasma by race
# per-panel adjusted R2
r2_lab = dat2_aim2 %>% group_by(RaceEthnicity) %>%
  do({fit <- lm(skincarotenoid ~ log2_serum_total,
                data = .)
  data.frame(adj_r2 = summary(fit)$adj.r.squared)}) %>% ungroup() %>%
  mutate(label = paste0("Adjusted R² = ", sprintf("%.3f", adj_r2)), x = -Inf, y = Inf)

# plotting
p1_race =
  ggplot(dat2_aim2, aes(x = log2_serum_total, y = skincarotenoid, color = RaceEthnicity, fill = RaceEthnicity)) +
  geom_point(size = 1.6, alpha = 0.9) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.55, alpha = 0.18) +
  facet_wrap(~ RaceEthnicity, ncol = 2) +
  geom_text(data = r2_lab, aes(x = x, y = y, label = label), inherit.aes = FALSE,
            hjust = -0.1, vjust = 5, size = 2.5) +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  base_theme_nc +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(size = 7, face = "bold"),
        panel.spacing = unit(2, "mm")) +
  coord_cartesian(clip = "off") +
  labs(x = expression(Log[2]~"Plasma Carotenoid Concentration (mcg/dL)"),
       y = "Skin Carotenoids Score")

ggsave("./plots_skin/cohort2_only_meta_skin_plasma_total_race_BasicModel.png", p1_race,
       width = 120, height = 95, units = "mm", dpi = 600)

######################## Model comparison
# different models
b1_df <- data.frame(model = c("Basic", "Basic + Lycopene", "Field-based", "Research-based", "Research + Lycopene"),
                    R2 = c(summary(model_basic)$r.squared,
                           summary(model_basic_lycopene)$r.squared,
                           summary(model_field)$r.squared,
                           summary(model_research)$r.squared,
                           summary(model_comp_lycopene)$r.squared))

b1_df$model <- factor(b1_df$model,
                      levels = c("Basic", "Basic + Lycopene", "Field-based", "Research-based", "Research + Lycopene"))

p2a =  
  ggplot(b1_df, aes(y = model, x = R2)) +
  geom_col(width = 0.45) +
  geom_text(aes(label = sprintf("%.3f", R2)),
            hjust = -0.15, size = 2.4, family = "Helvetica") +
  scale_x_continuous(limits = c(0, 0.8),
                     expand = expansion(mult = c(0, 0.05))) +
  base_theme_nc +
  theme(legend.position = "none",
        axis.text.y = element_text(size = 7),
        plot.title = element_text(hjust = 0.5)) +
  labs(x = expression(R^2), y = NULL)


ggsave("./plots_skin/cohort2_only_meta_model_comparison_field_research_MultipleModels.png", p2a,
       width = 85, height = 60, units = "mm", dpi = 600)

#### update color
b1_df$bar_group <- ifelse(
  grepl("Lycopene", b1_df$model, ignore.case = TRUE),
  "Lycopene", "Other")

p2a =  
  ggplot(b1_df, aes(y = model, x = R2, fill = bar_group)) +
  geom_col(width = 0.45) +
  geom_text(aes(label = sprintf("%.3f", R2)),
            hjust = -0.15, size = 2.4, family = "Helvetica") +
  scale_fill_manual(
    values = c(
      "Other" = "grey45",
      "Lycopene" = "#E34A33")) +   # lycopene-like red
  scale_x_continuous(limits = c(0, 0.8),
                     expand = expansion(mult = c(0, 0.05))) +
  base_theme_nc +
  theme(legend.position = "none",
        axis.text.y = element_text(size = 7),
        plot.title = element_text(hjust = 0.5)) +
  labs(x = expression(R^2), y = NULL)

ggsave("./plots_skin/cohort2_only_meta_model_comparison_field_research_MultipleModels_color.png", p2a,
       width = 85, height = 60, units = "mm", dpi = 600)

# research model with different species
b2_df <- data.frame(model = c("Lycopene", "Beta", "Alpha", "Lutein", "Cryptoxanthin"),
                    R2 = c(summary(model_basic_lycopene)$r.squared,
                           summary(model_basic_beta)$r.squared,
                           summary(model_basic_alpha)$r.squared,
                           summary(model_basic_lutein)$r.squared,
                           summary(model_basic_crypto)$r.squared))
b2_df$model <- factor(b2_df$model,
                      levels = c("Basic", "Lycopene", "Beta", "Alpha", "Lutein", "Cryptoxanthin"))

p2b =
  ggplot(b2_df, aes(y = model, x = R2)) +
  geom_col(width = 0.4, fill = "grey45") +
  geom_text(aes(label = sprintf("%.3f", R2)), hjust = -0.15, size = 2.2, family = "Helvetica") +
  scale_x_continuous(limits = c(0, 0.8), expand = expansion(mult = c(0, 0.05))) +
  scale_y_discrete(labels = c("Research" = "Research",
                              "Lycopene" = "Lycopene",
                              "Beta" = expression(beta*"-Carotene"),
                              "Alpha" = expression(alpha*"-Carotene"),
                              "Lutein" = "Lutein/Zeaxanthin",
                              "Cryptoxanthin" = expression(beta*"-Cryptoxanthin"))) +
  base_theme_nc +
  theme(legend.position = "none",
        axis.text.y = element_text(size = 7),
        plot.title = element_text(hjust = 0.5)) +
  labs(x = expression(R^2), y = NULL)

ggsave("./plots_skin/cohort2_only_meta_model_comparison_species_basic_composite.png", p2b,
       width = 85, height = 60, units = "mm", dpi = 600)

##### update color
b2_df$bar_group <- ifelse(
  as.character(b2_df$model) == "Lycopene",
  "Lycopene", "Other")

p2b =
  ggplot(b2_df, aes(y = model, x = R2, fill = bar_group)) +
  geom_col(width = 0.4) +
  geom_text(aes(label = sprintf("%.3f", R2)),
            hjust = -0.15, size = 2.2, family = "Helvetica") +
  scale_fill_manual(
    values = c(
      "Other" = "grey45",
      "Lycopene" = "#E34A33")) +
  scale_x_continuous(limits = c(0, 0.8),
                     expand = expansion(mult = c(0, 0.05))) +
  scale_y_discrete(labels = c("Research" = "Research",
                              "Lycopene" = "Lycopene",
                              "Beta" = expression(beta*"-Carotene"),
                              "Alpha" = expression(alpha*"-Carotene"),
                              "Lutein" = "Lutein/Zeaxanthin",
                              "Cryptoxanthin" = expression(beta*"-Cryptoxanthin"))) +
  base_theme_nc +
  theme(legend.position = "none",
        axis.text.y = element_text(size = 7),
        plot.title = element_text(hjust = 0.5)) +
  labs(x = expression(R^2), y = NULL)

ggsave("./plots_skin/cohort2_only_meta_model_comparison_species_basic_composite_color.png", p2b,
       width = 85, height = 60, units = "mm", dpi = 600)

######################## raw skin score vs species fraction
skin_species_long <- dat2_aim2 %>%
  select(skincarotenoid, RaceEthnicity, frac_lycopene, frac_beta, frac_alpha, frac_lutein, frac_cryptoxanthin) %>%
  pivot_longer(cols = starts_with("frac_"), names_to = "species", values_to = "fraction") %>%
  mutate(species = factor(species,
                          levels = c("frac_lycopene", "frac_beta", "frac_alpha", "frac_lutein", "frac_cryptoxanthin"),
                          labels = c("Lycopene", "\u03b2-Carotene", "\u03b1-Carotene", "Lutein/Zeaxanthin", "\u03b2-Cryptoxanthin")))

r2_species <- skin_species_long %>%
  group_by(species) %>%
  do({fit <- lm(skincarotenoid ~ fraction, data = .)
  data.frame(adj_r2 = summary(fit)$adj.r.squared)}) %>%
  ungroup() %>%
  mutate(label = paste0("Adjusted R² = ", sprintf("%.3f", adj_r2)), x = -Inf, y = Inf) 

base_theme_nc <- theme_classic() +
  theme(text = element_text(family = "Helvetica", size = 8),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 7, color = "black"),
        plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
        legend.position = c(0.2, 0.95),
        #legend.justification = c("right", "top"),
        legend.direction = "vertical",
        legend.key.size = unit(1, "mm"),
        legend.spacing.y = unit(1, "mm"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7),
        legend.background = element_rect(fill = NA, color = NA),
        legend.box.background = element_rect(fill = NA, color = NA),
        plot.margin = margin(t = 4, r = 6, b = 4, l = 6, unit = "pt"),
        panel.border = element_blank())

p_raw_species =
  ggplot(skin_species_long, aes(x = fraction, y = skincarotenoid)) +
  geom_point(aes(color = RaceEthnicity), alpha = 0.55, size = 1.2) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.55, color= "black", fill = "grey82") +
  geom_text(data = r2_species, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, hjust = -0.02, vjust = 1.15,
            size = 2.6, family = "Helvetica", color = "black") +
  facet_wrap(~ species, scales = "free_x", ncol = 3) +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  base_theme_nc +
  theme(legend.position = "bottom",
        legend.direction = "vertical",
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7),
        axis.title.y = element_text(size = 10, margin = margin(r = 10)),
        axis.title.x = element_text(size = 9, margin = margin(t = 6)),
        strip.background = element_blank(),
        strip.text = element_text(size = 8, face = "bold"),
        panel.spacing = unit(4, "mm"),
        plot.margin = margin(t = 5, r = 6, b = 5, l = 12, unit = "pt")) +
  coord_cartesian(clip = "off") +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(size = 7, face = "bold"),
        panel.spacing = unit(2, "mm")) +
  coord_cartesian(clip = "off") +
  ylim(0, 700) +
  labs(x = "Plasma Species Fraction",
       y = "Skin Carotenoids Score")

ggsave("./plots_skin/cohort2_only_meta_skin_vs_species_fraction_race.png", p_raw_species,
       width = 170, height = 110, units = "mm", dpi = 600)

######################## residuals from the research-->basic model vs species fraction
# meta$resid_research = resid(model_research)
dat2_aim2$resid_basic = resid(model_basic)

## plot residual vs lycopene fraction
label_c <- paste0("\u03b2 = ", sprintf("%.1f", coef(model_basic_lycopene)["frac_lycopene"]),
                  "\nP = 1.32 \u00d7 10^-15")
p3 =   
  ggplot(dat2_aim2, aes(x = frac_lycopene, y = resid_basic)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, color = "grey45") +
  geom_point(aes(color = RaceEthnicity), size = 1.8, alpha = 0.9, shape = 6) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6, fill = "grey80") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  annotate("text",
           x = quantile(dat2_aim2$frac_lycopene, 0.97, na.rm = TRUE),
           y = quantile(dat2_aim2$resid_basic, 0.98, na.rm = TRUE),
           label = label_c,
           hjust = 0.35, vjust = 0,
           size = 2.6, family = "Helvetica") +
  base_theme_nc +
  theme(legend.position = "none") +
  labs(x = "Plasma Lycopene Fraction",
       y = "Residual Skin Carotenoids")

ggsave("./plots_skin/cohort2_only_meta_residual_vs_lycopene_basic.png", p3,
       width = 85, height = 60, units = "mm", dpi = 600)


## plot residual vs non-lycopene fraction
resid_species_long <- dat2_aim2 %>%
  select(RaceEthnicity, resid_basic, frac_lycopene, frac_beta, frac_alpha, frac_lutein, frac_cryptoxanthin) %>%
  pivot_longer(cols = starts_with("frac_"), names_to = "species", values_to = "fraction") %>%
  mutate(species = factor(species,
                          levels = c("frac_lycopene", "frac_beta", "frac_alpha", "frac_lutein", "frac_cryptoxanthin"),
                          labels = c("Lycopene", "\u03b2-Carotene", "\u03b1-Carotene",
                                     "Lutein/Zeaxanthin", "\u03b2-Cryptoxanthin")))

r2_resid_species <- resid_species_long %>%
  group_by(species) %>%
  do({fit <- lm(resid_basic ~ fraction, data = .)
  data.frame(adj_r2 = summary(fit)$adj.r.squared)}) %>%
  ungroup() %>%
  mutate(label = paste0("Adjusted R² = ", sprintf("%.3f", adj_r2)), x = -Inf, y = Inf)

p_resid_species = 
  ggplot(resid_species_long, 
         aes(x = fraction, y = resid_basic, color = species, fill = species)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.35, color = "grey50") +
  geom_point(aes(color = RaceEthnicity), alpha = 0.75, size = 1.2, shape = 6) +
  geom_smooth(method = "lm", se = TRUE, linewidth = 0.55, color= "black", fill = "grey82") +
  geom_text(data = r2_resid_species,
            aes(x = x, y = y, label = label),
            inherit.aes = FALSE,
            hjust = -0.05, vjust = 1.1,
            size = 2.4, family = "Helvetica", color = "black") +
  facet_wrap(~ species, scales = "free_x", ncol = 3) +
  scale_color_viridis_d(option = "D", guide = "none") +
  scale_fill_viridis_d(option = "D", guide = "none") +
  base_theme_nc +
  theme(legend.position = "none",
        strip.background = element_blank(),
        strip.text = element_text(size = 7, face = "bold"),
        panel.spacing = unit(2, "mm")) +
  ylim(-225, 225) +
  coord_cartesian(clip = "off") +
  labs(x = "Plasma Species Fraction",
       y = "Residual Skin Carotenoids")

ggsave("./plots_skin/cohort2_only_meta_basic_residual_skin_vs_species_fraction.png", p_resid_species,
       width = 170, height = 110, units = "mm", dpi = 600)   
############################################ Plotting ############################################


############################################ host factors ############################################
# Define discordance - aka the core phenotype, can then be used for downstream host factors and genetic/ancestry factors analyses
# basic composition model - aka the expected model
model_basic_lycopene <- lm(skincarotenoid ~ log2_serum_total + frac_lycopene, 
                           data = dat2_aim2)

dat2_aim2$discordance = resid(model_basic_lycopene)
dim(dat2_aim2)

write.table(dat2_aim2,
            "./supporting_files/phenotype_Aim2only_all_fraction_discordance.csv",
            sep = ",", quote = F, row.names = F, col.names = T)

# fit one host-factor model - plasma explains expected skin (model_basic_lycopene); host factors explain departures from expectation (discordance)
model_discor <- lm(discordance ~ bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index +
                     age + sex_screening + race_ethn + site, 
                   data = dat2_aim2)

############################################# check the robustness of the model ############################################
# check multicollinearity, if host-factors are correlated so coefficients are being distorted by strong collinearity
car::vif(model_discor) 

# check influential observations: participants who, if removed, would noticeably change the fitted model.
plot(model_discor, which = 4)
cd <- cooks.distance(model_discor)

sort(cd, decreasing = TRUE)[1:10]
which(cd > 4 / nobs(model_discor))

# residuals vs leverage plot with Cook’s-distance contours
plot(model_discor, which = 5)

# sensitivity analysis and compare the conclusions
idx_flag <- c(4, 32, 78)

model_discor_sens <- update(model_discor, 
                            subset = !(seq_len(nrow(dat2_aim2)) %in% idx_flag))

summary(model_discor)
summary(model_discor_sens)

#
car::Anova(model_discor, type = 2)


############################################ Plotting ############################################
# robust standard errors
library(sandwich)
library(lmtest)

V_bmi = vcovHC(model_discor, type = "HC3")
coeftest(model_discor, vcov = V_bmi)

# IQR effects
terms_host = c("bmi", "Total_Cholesterol", "dc_hemo_index", "dc_mela_index")
term_labels = c("BMI", "Total cholesterol", "Hemoglobin index", "Melanin index")

iqr_vals = sapply(dat2_aim2[terms_host], IQR, na.rm = TRUE)

b  = coef(model_discor)[terms_host]
se = sqrt(diag(V_bmi))[terms_host]

df_bmi <- data.frame(term = factor(term_labels, levels = rev(term_labels)),
                     est  = b * iqr_vals,
                     lcl  = (b - 1.96 * se) * iqr_vals,
                     ucl  = (b + 1.96 * se) * iqr_vals)


# reduced models for each block
m_no_bmi <- update(model_discor, . ~ . - bmi)
m_no_chol <- update(model_discor, . ~ . - Total_Cholesterol)
m_no_hemo <- update(model_discor, . ~ . - dc_hemo_index)
m_no_mela <- update(model_discor, . ~ . - dc_mela_index)
m_no_optics <- update(model_discor, . ~ . - dc_hemo_index - dc_mela_index)

# block partial R-square
partial_r2 <- c(BMI = (deviance(m_no_bmi) - deviance(model_discor)) / deviance(m_no_bmi),
                Cholesterol = (deviance(m_no_chol) - deviance(model_discor)) / deviance(m_no_chol),
                Hemoglobin = (deviance(m_no_hemo) - deviance(model_discor)) / deviance(m_no_hemo),
                Melanin = (deviance(m_no_mela) - deviance(model_discor)) / deviance(m_no_mela))

# as function format
block_pr2 <- function(full, reduced) {
  (deviance(reduced) - deviance(full)) / deviance(reduced)
}

df_block <- data.frame(block = factor(c("Adiposity", "Lipid transport", "Hemoglobin", "Melanin"),
                                      levels = rev(c("Adiposity", "Lipid transport", "Hemoglobin", "Melanin"))),
                       pr2 = c(block_pr2(model_discor, m_no_bmi), 
                               block_pr2(model_discor, m_no_chol), 
                               block_pr2(model_discor, m_no_hemo), 
                               block_pr2(model_discor, m_no_mela)))

df_block$lab <- sprintf("%.3f", df_block$pr2)

# 3 blocks
df_block3 <- data.frame(block = factor(c("Adiposity", "Lipid transport", "Optics"),
                                       levels = rev(c("Adiposity", "Lipid transport", "Optics"))), 
                        pr2 = c(block_pr2(model_discor, m_no_bmi), 
                                block_pr2(model_discor, m_no_chol), 
                                block_pr2(model_discor, m_no_optics)))

df_block3$lab <- sprintf("%.3f", df_block3$pr2)

df_block3[1,3] = c("<0.001")

################ Export Intervention baseline results for combined cohorts host factor effect ################
dir.create(
  "./plots_skin/combined_cohorts_host_factors",
  recursive = TRUE,
  showWarnings = FALSE)

saveRDS(
  list(effects = df_bmi,
       blocks = df_block3[, c("block", "pr2")],
       iqr = setNames(
         as.numeric(iqr_vals[terms_host]),
         term_labels),
       n = nobs(model_discor)),
  file = "./plots_skin/combined_cohorts_host_factors/Intervention_cohort_host_factors.rds")

################ Export Intervention baseline results for combined cohorts host factor effect ################

# plot
library(ggplot2)

base_theme_nc <- theme_classic() +
  theme(text = element_text(family = "Helvetica", size = 8),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 7, color = "black"),
        plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
        legend.position = c(0.2, 0.95),
        #legend.justification = c("right", "top"),
        legend.direction = "vertical",
        legend.key.size = unit(1, "mm"),
        legend.spacing.y = unit(1, "mm"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7),
        legend.background = element_rect(fill = NA, color = NA),
        legend.box.background = element_rect(fill = NA, color = NA),
        plot.margin = margin(t = 4, r = 6, b = 4, l = 6, unit = "pt"),
        panel.border = element_blank())

p_forest =
  ggplot(df_bmi, aes(x = est, y = term)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey45") +
  geom_errorbarh(aes(xmin = lcl, xmax = ucl), height = 0.15, size = 0.7) +
  geom_point(size = 2.8) +
  labs(x = "Adjusted change in mismatch per IQR increase",
       y = NULL) +
  base_theme_nc

ggsave("./plots_skin/cohort2_only_meta_host_factors_forest_bmi.png", p_forest,
       width = 85, height = 60, units = "mm", dpi = 600) 

p_block3 =
  ggplot(df_block3, aes(x = pr2, y = block)) +
  geom_col(width = 0.6, fill = "grey45") +
  geom_text(aes(label = lab), hjust = -0.1, size = 2.3, family = "Helvetica") +
  scale_y_discrete(
    labels = c("Adiposity" = "Adiposity:
               BMI",
               "Lipid transport" = "Lipid transport proxy:
               total cholesterol",
               "Optics" = "Skin/readout indices:
               hemoglobin + melanin")) +
  scale_x_continuous(
    limits = c(0, max(df_block3$pr2) * 1.25),
    expand = c(0, 0)) +
  labs(x = expression("Block partial " * R^2), y = NULL) +
  base_theme_nc

ggsave("./plots_skin/cohort2_only_meta_host_factors_block3_bmi.png", p_block3,
       width = 85, height = 60, units = "mm", dpi = 600)   
############################################ Plotting ############################################

##################################################################################################
###### if the composition-adjusted discordance show a stable between-person component, 
###### if it also changes over time with intervention
# the dataset with aim2 only participants and 3 visits
meta2.filled_aim2 = meta2.filled %>% 
  filter(screener2_pptid %in% dat2_aim2$screener2_pptid) %>%
  filter(redcap_event_name %in% c("baseline_study_vis_arm_1",
                                  "week_3_study_visit_arm_1",
                                  "week_6_study_visit_arm_1")) %>%
  mutate(visit = factor(redcap_event_name,
                        levels = c("baseline_study_vis_arm_1",
                                   "week_3_study_visit_arm_1",
                                   "week_6_study_visit_arm_1"),
                        labels = c("Baseline", "Week 3", "Week 6")),
         arm = factor(track_tx_group),
         site = factor(screener2_site),
         sex = factor(screener2_sex),
         race_ethn = factor(screener2_race))
  
# rename for reuse the models from cohort 1
library(dplyr)
meta2.filled_aim2 <- meta2.filled_aim2 %>% rename(skincarotenoid   = dc2_avg_vm,
                                                  log2_serum_total = log2_serumcarotenoid,
                                                  age              = screener2_age,
                                                  bmi              = dc2_avg_bmi3,
                                                  Total_Cholesterol = Total_Cholesterol, 
                                                  dc_mela_index    = dc2_avg_mi,
                                                  dc_hemo_index    = dc2_avg_hi)
                                  

# Expected-skin model at baseline
model_basic_lycopene <- lm(skincarotenoid ~ log2_serum_total + frac_lycopene, 
                           data = dat2_aim2)

# apply to all 3 visits
meta2.filled_aim2$pred_skin = predict(model_basic_lycopene, newdata = meta2.filled_aim2)
meta2.filled_aim2$discordance = meta2.filled_aim2$skincarotenoid - meta2.filled_aim2$pred_skin

# mixed model
library(lmerTest)
model_mixed <- lmer(discordance ~ visit * arm + site + (1 | screener2_pptid),
                    data = meta2.filled_aim2,
                    REML = TRUE)
anova(model_mixed)

# intraclass Correlation Coefficient (ICC) - assess the reliability or consistency of measurements
# determining how similar data points are within the same group
vc = as.data.frame(VarCorr(model_mixed))
var_between = vc$vcov[vc$grp == "screener2_pptid"]
var_within  = vc$vcov[vc$grp == "Residual"]
icc = var_between / (var_between + var_within)
icc

# discordance coralation baseline vs week 6 and week 3
library(tidyr)
library(dplyr)

pairs_2C6 <- meta2.filled_aim2 %>%
  filter(visit %in% c("Baseline", "Week 6")) %>%
  select(screener2_pptid, arm, visit, discordance) %>%
  pivot_wider(names_from = visit, values_from = discordance) %>%
  filter(!is.na(Baseline), !is.na(`Week 6`))

pairs_2C3 <- meta2.filled_aim2 %>%
  filter(visit %in% c("Baseline", "Week 3")) %>%
  select(screener2_pptid, arm, visit, discordance) %>%
  pivot_wider(names_from = visit, values_from = discordance) %>%
  filter(!is.na(Baseline), !is.na(`Week 3`))

# correlation
cor.test(pairs_2C6$Baseline, pairs_2C6$`Week 6`, method = "spearman")
cor.test(pairs_2C3$Baseline, pairs_2C3$`Week 3`, method = "spearman")

lab_discor = paste0("ICC = ", sprintf("%.3f", icc), "\n",
                    "Spearman rho = ", sprintf("%.3f", 0.6779045))

lab_discor3 = paste0("ICC = ", sprintf("%.3f", icc), "\n",
                    "Spearman rho = ", sprintf("%.3f", 0.6736393))
# plot
base_theme_nc <- theme_classic() +
  theme(text = element_text(family = "Helvetica", size = 8),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 7, color = "black"),
        plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
        legend.position = c(0.2, 0.88),
        #legend.justification = c("right", "top"),
        legend.direction = "vertical",
        legend.key.size = unit(2, "mm"),
        legend.spacing.y = unit(2, "mm"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7),
        legend.background = element_rect(fill = NA, color = NA),
        legend.box.background = element_rect(fill = NA, color = NA),
        plot.margin = margin(t = 4, r = 6, b = 4, l = 6, unit = "pt"),
        panel.border = element_blank())

pairs_2C6$arm <- factor(pairs_2C6$arm,
                        levels = c(1, 2, 3),
                        labels = c("Control", "Moderate", "High"),
                        ordered = TRUE)

p_discor_r6 =  
ggplot(pairs_2C6, aes(x = Baseline, y = `Week 6`, color = arm)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "black") +
  geom_point(size = 1.8, alpha = 1, shape = 25) +
  labs(x = "Baseline skin-plasma mismatch",
       y = "Week 6 skin-plasma mismatch") +
  scale_color_manual(values = c("Control"  = "olivedrab4",   # light
                                "Moderate" = "gold",   # medium
                                "High"     = "darkorange"),
                     labels = c("Control", "Moderate", "High"), 
                     name = "Treatment") +
  base_theme_nc +
  annotate("text", x = 60, y = -60, label = lab_discor,
           hjust = 0, vjust = 1, size = 2.35, family = "Helvetica")

ggsave("./plots_skin/cohort2_only_modelbasic_discordance_cooralation_baseline_week6.png", p_discor_r6,
       width = 65, height = 60, units = "mm", dpi = 600) 

pairs_2C3$arm <- factor(pairs_2C3$arm,
                        levels = c(1, 2, 3),
                        labels = c("Control", "Moderate", "High"),
                        ordered = TRUE)
p_discor_r3 =  
  ggplot(pairs_2C3, aes(x = Baseline, y = `Week 3`, color = arm)) +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = "black") +
  geom_point(size = 1.8, alpha = 1, shape = 25) +
  labs(x = "Baseline skin-plasma mismatch",
       y = "Week 3 skin-plasma mismatch") +
  scale_color_manual(values = c("Control"  = "olivedrab4",   # light
                                "Moderate" = "gold",   # medium
                                "High"     = "darkorange"),
                     labels = c("Control", "Moderate", "High"), 
                     name = "Treatment") +
  base_theme_nc +
  annotate("text", x = 50, y = -170, label = lab_discor3,
           hjust = 0, vjust = 1, size = 2.35, family = "Helvetica")

ggsave("./plots_skin/cohort2_only_modelbasic_discordance_cooralation_baseline_week3.png", p_discor_r3,
       width = 65, height = 60, units = "mm", dpi = 600) 


#################################### estimated marginal means from the mixed model
library(emmeans)

summary(model_mixed)

emm_2C <- emmeans(model_mixed,
                  ~ visit * arm,
                  weights = "proportional")

emm_2C_df <- as.data.frame(emm_2C)

emm_2C_df$visit <- factor(emm_2C_df$visit,
                          levels = c("Baseline", "Week 3", "Week 6"))
  
emm_2C_df$arm <- factor(emm_2C_df$arm,
                        levels = c(1, 2, 3),
                        labels = c("Control", "Moderate", "High"),
                        ordered = TRUE)

base_theme_nc <- theme_classic() +
  theme(text = element_text(family = "Helvetica", size = 8),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 7, color = "black"),
        plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
        legend.position = c(0.4, 0.95),
        #legend.justification = c("right", "top"),
        legend.direction = "horizontal",
        legend.key.size = unit(2, "mm"),
        legend.spacing.y = unit(2, "mm"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7),
        legend.background = element_rect(fill = NA, color = NA),
        legend.box.background = element_rect(fill = NA, color = NA),
        plot.margin = margin(t = 4, r = 6, b = 4, l = 6, unit = "pt"),
        panel.border = element_blank()) 

p_2C_line =
ggplot(emm_2C_df,
       aes(x = visit, y = emmean, group = arm, color = arm)) +
  geom_hline(yintercept = 0, linetype = 2, color = "grey50", linewidth = 0.4) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 1.8) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                width = 0.07, linewidth = 0.6) +
  scale_color_manual(values = c("Control"  = "olivedrab4",
                                "Moderate" = "gold",
                                "High"     = "darkorange"),
                     labels = c("Control", "Moderate", "High"), 
                     name = "Treatment") +
  labs(x = NULL, y = "Estimated marginal mean mismatch") +
  base_theme_nc +
  guides(color = guide_legend(nrow = 1, title.position = "top")) +
  annotate("text", x = 2, y = -40, label = "P[visit x treatment] = 2.37 x 10^-4",
           hjust = 0, vjust = 1, size = 2.3, family = "Helvetica")

# "P[visit x arm] = 2.37 x 10^-4")

ggsave("./plots_skin/cohort2_only_modelbasic_discordance_by_week.png", p_2C_line,
       width = 85, height = 60, units = "mm", dpi = 600)     
