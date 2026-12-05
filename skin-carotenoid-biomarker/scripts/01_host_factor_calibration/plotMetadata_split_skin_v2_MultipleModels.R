## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# metadata
setwd(CAROT_WORKDIR)
workdir = getwd()

list.files("./", all.files = T)

library(ggplot2)

#meta = read.csv("./supporting_files/Aim1datafile_10_1_2021.csv")
meta = read.csv("./supporting_files/Aim1datafile 10_1_2021_nem.csv", header = T)
head(meta)
names(meta)
dim(meta)

meta$race_ethn = factor(meta$race_ethn)
meta$sex_screening = factor(meta$sex_screening)

#c("1-Non-Hispanic Black", "2-Asian", "3-Non-Hispanic White", "4-Hispanic")
meta$Race_Ethnicity = c("1-Non-Hispanic Black")
meta[meta$race_ethn == 2,]$Race_Ethnicity = c("2-Asian")
meta[meta$race_ethn == 3,]$Race_Ethnicity = c("3-Non-Hispanic White")
meta[meta$race_ethn == 4,]$Race_Ethnicity = c("4-Hispanic")

table(meta$Race_Ethnicity)

# meta$RaceEthnicity = c("Non-Hispanic Black (1)")
# meta[meta$race_ethn == 2,]$RaceEthnicity = c("Asian (2)")
# meta[meta$race_ethn == 3,]$RaceEthnicity = c("Non-Hispanic White (3)")
# meta[meta$race_ethn == 4,]$RaceEthnicity = c("Hispanic (4)")

meta$RaceEthnicity = c("Non-Hispanic Black")
meta[meta$race_ethn == 2,]$RaceEthnicity = c("Asian")
meta[meta$race_ethn == 3,]$RaceEthnicity = c("Non-Hispanic White")
meta[meta$race_ethn == 4,]$RaceEthnicity = c("Hispanic")

table(meta$RaceEthnicity)
meta$RaceEthnicity = factor(meta$RaceEthnicity)

# log2 transformation
# meta$log2_skin = log2(meta$skincarotenoid)
meta$log2_serum_total = log2(meta$serumcarotenoid_mcg.dL)
meta$log2_Serumalpha_Carotene = log2(meta$Serumalpha_Carotene_mcg.dL)
meta$log2_SerumTotal_beta_Carotene = log2(meta$SerumTotal_beta_Carotene_mcg.dL)
meta$log2_SerumTotal_Lycopene = log2(meta$SerumTotal_Lycopene_mcg.dL)
meta$log2_Serumcryptoxanthin = log2(meta$Serumcryptoxanthin_mcg.dL)
meta$log2_Serumlutein_zeaxanthin = log2(meta$Serumlutein_zeaxanthin_mcg.dL)

meta$log2_foodcarotenoid = log2(meta$foodcarotenoid)
meta$log2_food_bcar = log2(meta$food_bcar_wo_mcg.d)
meta$log2_food_acar = log2(meta$food_acar_wo_mcg.d)
meta$log2_food_bcryp = log2(meta$food_bcryp_wo_mcg.d)
meta$log2_food_lyco = log2(meta$food_lyco_wo_mcg.d)
meta$log2_food_lut = log2(meta$food_lut_wo_mcg.d)

# species fraction
meta$total_species =
  meta$Serumalpha_Carotene_mcg.dL +
  meta$SerumTotal_beta_Carotene_mcg.dL +
  meta$SerumTotal_Lycopene_mcg.dL +
  meta$Serumcryptoxanthin_mcg.dL +
  meta$Serumlutein_zeaxanthin_mcg.dL

meta$frac_lycopene = meta$SerumTotal_Lycopene_mcg.dL / meta$total_species
meta$frac_beta = meta$SerumTotal_beta_Carotene_mcg.dL / meta$total_species
meta$frac_alpha = meta$Serumalpha_Carotene_mcg.dL / meta$total_species
meta$frac_lutein = meta$Serumlutein_zeaxanthin_mcg.dL / meta$total_species
meta$frac_cryptoxanthin = meta$Serumcryptoxanthin_mcg.dL / meta$total_species

# inspect which variables are causing dropped rows
vars_total <- c("skincarotenoid", "log2_serum_total", "age", "sex_screening",
                "race_ethn", "bmi", "Total_Cholesterol",
                "dc_hemo_index", "dc_mela_index")

# colSums(is.na(meta[, vars_total]))
meta = meta[complete.cases(meta[, vars_total]), ]
dim(meta)

########### check if meta$total_species and serumcarotenoid_mcg.dL identical or close to each other ###########
ggplot(data = meta, aes(x = serumcarotenoid_mcg.dL, y = total_species)) +
  geom_point(size = 3) +
  geom_smooth(method = "lm", se = FALSE)

#### they are numerically identical

#### thus, sensitivity check for non-lycopene species.
meta$serum_non_lycopene =
  meta$Serumalpha_Carotene_mcg.dL +
  meta$SerumTotal_beta_Carotene_mcg.dL +
  meta$Serumcryptoxanthin_mcg.dL +
  meta$Serumlutein_zeaxanthin_mcg.dL

meta$log2_serum_non_lycopene = log2(meta$serum_non_lycopene)

################################################## published models in 2022 and 2023 papers ##################################################
# field-based model
model_field <- lm(skincarotenoid ~ log2_serum_total + age + sex_screening + race_ethn + bmi ,
                  data = meta)

# research-based model
model_research <- lm(skincarotenoid ~ log2_serum_total + 
                       age + sex_screening + race_ethn + bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index,
                     data = meta)

anova(model_field, model_research)

# test whether the slope differs by race/ethnicity in the research-based model
model_int <- lm(skincarotenoid ~ log2_serum_total * race_ethn + 
                  age + sex_screening + bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index,
                data = meta)

anova(model_research, model_int)

# composition model
model_comp_lycopene <- lm(skincarotenoid ~ log2_serum_total + frac_lycopene + 
                            age + sex_screening + race_ethn + 
                            bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index, 
                          data = meta)

model_comp_beta <- lm(skincarotenoid ~ log2_serum_total + frac_beta +                             
                        age + sex_screening + race_ethn + 
                        bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index, 
                      data = meta)

model_comp_alpha <- lm(skincarotenoid ~ log2_serum_total + frac_alpha +                             
                         age + sex_screening + race_ethn + 
                         bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index, 
                       data = meta)

model_comp_lutein <- lm(skincarotenoid ~ log2_serum_total + frac_lutein +                             
                          age + sex_screening + race_ethn + 
                          bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index, 
                        data = meta)

model_comp_crypto <- lm(skincarotenoid ~ log2_serum_total + frac_cryptoxanthin +                             
                          age + sex_screening + race_ethn + 
                          bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index, 
                        data = meta)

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

# check sensitivity with log2_foodcarotenoid
model_comp_lycopene_food <- lm(
  skincarotenoid ~ log2_serum_total + frac_lycopene + log2_foodcarotenoid +
    age + sex_screening + race_ethn + bmi +
    Total_Cholesterol + dc_hemo_index + dc_mela_index,
  data = meta
)

summary(model_comp_lycopene_food)
################################################## published models in 2022 and 2023 papers ##################################################
################################################## models for the discordance study ##################################################
# baseline model
model_basic <- lm(skincarotenoid ~ log2_serum_total,
                  data = meta)

# basic composition model
model_basic_lycopene <- lm(skincarotenoid ~ log2_serum_total + frac_lycopene, 
                          data = meta)

model_basic_beta <- lm(skincarotenoid ~ log2_serum_total + frac_beta, 
                      data = meta)

model_basic_alpha <- lm(skincarotenoid ~ log2_serum_total + frac_alpha, 
                       data = meta)

model_basic_lutein <- lm(skincarotenoid ~ log2_serum_total + frac_lutein, 
                        data = meta)

model_basic_crypto <- lm(skincarotenoid ~ log2_serum_total + frac_cryptoxanthin, 
                        data = meta)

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

################ Non-lycopene sensitivity calibration models ################
# Alternative to Basic + Lycopene.
model_basic_nonL <- lm(skincarotenoid ~ log2_serum_non_lycopene,
                       data = meta)

# Alternative to Research + Lycopene.
# Retain every non-plasma covariate from the original model.
model_comp_nonL <- update(model_comp_lycopene, . ~ . - log2_serum_total - frac_lycopene + log2_serum_non_lycopene, 
                          data = meta)
# equal to this format
# model_comp_nonL <- lm(skincarotenoid ~ log2_serum_non_lycopene + 
#                         age + sex_screening + race_ethn + 
#                         bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index, 
#                       data = meta)
# composition model
# model_comp_lycopene <- lm(skincarotenoid ~ log2_serum_total + frac_lycopene + 
#                             age + sex_screening + race_ethn + 
#                             bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index, 
#                           data = meta)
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
  ggplot(meta, aes(x = log2_serum_total, y = skincarotenoid)) +
  geom_point(aes(color = RaceEthnicity), size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6, fill = "grey80") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  base_theme_nc +
  annotate("text", hjust = 0, vjust = 1, size = 2.5, x = 7.5, y = 150,
           label = paste0("Adjusted R² = ", sprintf("%.3f", summary(model_research)$adj.r.squared), "\nP < 2.2e-16")) +
  labs(x = expression(Log[2]~"Plasma Carotenoid Concentration (mcg/dL)"),
       y = "Skin Carotenoids Score")

ggsave("./plots_skin/meta_skin_plasma_total.png", p1,
       width = 85, height = 60, units = "mm", dpi = 600)

# skin vs plasma by race
# per-panel adjusted R2
r2_lab = meta %>% group_by(RaceEthnicity) %>%
  do({fit <- lm(skincarotenoid ~ log2_serum_total,
                data = .)
  data.frame(adj_r2 = summary(fit)$adj.r.squared)}) %>% ungroup() %>%
  mutate(label = paste0("Adjusted R² = ", sprintf("%.3f", adj_r2)), x = -Inf, y = Inf)

# plotting
p1_race =
  ggplot(meta, aes(x = log2_serum_total, y = skincarotenoid, color = RaceEthnicity, fill = RaceEthnicity)) +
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

ggsave("./plots_skin/meta_skin_plasma_total_race_BasicModel.png", p1_race,
       width = 120, height = 95, units = "mm", dpi = 600)


######################## Model comparison
# different models
b1_df <- data.frame(model = c("Basic", "Basic + Lycopene", "Field-based", "Research-based", "Research + Lycopene"),
                    R2 = c(summary(model_basic)$adj.r.squared,
                           summary(model_basic_lycopene)$adj.r.squared,
                           summary(model_field)$adj.r.squared,
                           summary(model_research)$adj.r.squared,
                           summary(model_comp_lycopene)$adj.r.squared))

b1_df$model <- factor(b1_df$model,
                      levels = c("Basic", "Basic + Lycopene", "Field-based", "Research-based", "Research + Lycopene"))

p2a =  
  ggplot(b1_df, aes(y = model, x = R2)) +
  geom_col(width = 0.45, fill = "grey45") +
  geom_text(aes(label = sprintf("%.3f", R2)),
            hjust = -0.15, size = 2.4, family = "Helvetica") +
  scale_x_continuous(limits = c(0, 0.8),
                     expand = expansion(mult = c(0, 0.05))) +
  base_theme_nc +
  theme(legend.position = "none",
        axis.text.y = element_text(size = 7),
        plot.title = element_text(hjust = 0.5)) +
  labs(x = expression("Adjusted "*R^2), y = NULL)

ggsave("./plots_skin/meta_model_comparison_field_research_MultipleModels_adj.png", p2a,
       width = 85, height = 60, units = "mm", dpi = 600)

################# update color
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
  labs(x = expression("Adjusted " *R^2), y = NULL)

ggsave("./plots_skin/meta_model_comparison_field_research_MultipleModels_color_adj.png", p2a,
       width = 85, height = 60, units = "mm", dpi = 600)

# research model with different species
b2_df <- data.frame(model = c("Lycopene", "Beta", "Alpha", "Lutein", "Cryptoxanthin"),
                    R2 = c(summary(model_basic_lycopene)$adj.r.squared,
                           summary(model_basic_beta)$adj.r.squared,
                           summary(model_basic_alpha)$adj.r.squared,
                           summary(model_basic_lutein)$adj.r.squared,
                           summary(model_basic_crypto)$adj.r.squared))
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
  labs(x = expression("Adjusted " *R^2), y = NULL)

ggsave("./plots_skin/meta_model_comparison_species_basic_composite_adj.png", p2b,
       width = 85, height = 60, units = "mm", dpi = 600)

############ update color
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
  labs(x = expression("Adjusted " *R^2), y = NULL)

ggsave("./plots_skin/meta_model_comparison_species_basic_composite_color_adj.png", p2b,
       width = 85, height = 60, units = "mm", dpi = 600)

######################## raw skin score vs species fraction
skin_species_long <- meta %>%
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

ggsave("./plots_skin/meta_skin_vs_species_fraction_race.png", p_raw_species,
       width = 170, height = 110, units = "mm", dpi = 600)

######################## residuals from the research-->basic model vs species fraction
# meta$resid_research = resid(model_research)
meta$resid_basic = resid(model_basic)

## plot residual vs lycopene fraction
label_c <- paste0("\u03b2 = ", sprintf("%.1f", coef(model_basic_lycopene)["frac_lycopene"]),
                  "\nP = 1.32 \u00d7 10^-15")
p3 =   
  ggplot(meta, aes(x = frac_lycopene, y = resid_basic)) +
  geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.4, color = "grey45") +
  geom_point(aes(color = RaceEthnicity), size = 1.8, alpha = 0.9, shape = 6) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linewidth = 0.6, fill = "grey80") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  annotate("text",
           x = quantile(meta$frac_lycopene, 0.97, na.rm = TRUE),
           y = quantile(meta$resid_basic, 0.98, na.rm = TRUE),
           label = label_c,
           hjust = 0.35, vjust = 0,
           size = 2.6, family = "Helvetica") +
  base_theme_nc +
  theme(legend.position = "none") +
  labs(x = "Plasma Lycopene Fraction",
       y = "Residual Skin Carotenoids")

ggsave("./plots_skin/meta_residual_vs_lycopene_basic.png", p3,
       width = 85, height = 60, units = "mm", dpi = 600)


## plot residual vs non-lycopene fraction
resid_species_long <- meta %>%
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

ggsave("./plots_skin/meta_basic_residual_skin_vs_species_fraction.png", p_resid_species,
       width = 170, height = 110, units = "mm", dpi = 600)   
############################################ Plotting ############################################


############################################ host factors ############################################
# Define discordance - aka the core phenotype, can then be used for downstream host factors and genetic/ancestry factors analyses
# basic composition model - aka the expected model
model_basic_lycopene <- lm(skincarotenoid ~ log2_serum_total + frac_lycopene, 
                           data = meta)

meta$discordance = resid(model_basic_lycopene)
dim(meta)

write.table(meta,
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_fraction_discordance.csv",
            sep = ",", quote = F, row.names = F, col.names = T)

# fit one host-factor model - plasma explains expected skin (model_basic_lycopene); host factors explain departures from expectation (discordance)
model_discor <- lm(discordance ~ bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index +
                     age + sex_screening + race_ethn, 
                   data = meta)

################ Non-lycopene sensitivity calibration: host-factor model ################
# Separate data object: preserve meta$discordance.
meta$discordance_nonL = residuals(model_basic_nonL)

# Same host-factor predictors and demographic covariates.
model_discor_nonL <- lm(discordance_nonL ~ bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index +
                          age + sex_screening + race_ethn,
                        data = meta)

# bmi vs. bodyfat
model_discor_fat <- lm(discordance ~ bodyfat + Total_Cholesterol + dc_hemo_index + dc_mela_index +
                     age + sex_screening + race_ethn, 
                   data = meta)

############################################# check the robustness of the model ############################################
# check multicollinearity, if host-factors are correlated so coefficients are being distorted by strong collinearity
car::vif(model_discor) 
car::vif(model_discor_fat)

# check influential observations: participants who, if removed, would noticeably change the fitted model.
plot(model_discor, which = 4)
cd <- cooks.distance(model_discor)

sort(cd, decreasing = TRUE)[1:10]
which(cd > 4 / nobs(model_discor))

# residuals vs leverage plot with Cook’s-distance contours
plot(model_discor, which = 5)

# sensitivity analysis and compare the conclusions
idx_flag <- c(100, 179, 191)

model_discor_sens <- update(model_discor, 
                            subset = !(seq_len(nrow(meta)) %in% idx_flag))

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

V_fat = vcovHC(model_discor_fat, type = "HC3")
coeftest(model_discor_fat, vcov = V_fat)

# IQR effects
terms_host = c("bmi", "Total_Cholesterol", "dc_hemo_index", "dc_mela_index")
term_labels = c("BMI", "Total cholesterol", "Hemoglobin index", "Melanin index")

terms_host_fat = c("bodyfat", "Total_Cholesterol", "dc_hemo_index", "dc_mela_index")
term_labels_fat = c("Bodyfat", "Total cholesterol", "Hemoglobin index", "Melanin index")

iqr_vals = sapply(meta[terms_host], IQR, na.rm = TRUE)

iqr_vals_fat = sapply(meta[terms_host_fat], IQR, na.rm = TRUE)

b  = coef(model_discor)[terms_host]
se = sqrt(diag(V_bmi))[terms_host]

b_fat  = coef(model_discor_fat)[terms_host_fat]
se_fat = sqrt(diag(V_fat))[terms_host_fat]

df_bmi <- data.frame(term = factor(term_labels, levels = rev(term_labels)),
                     est  = b * iqr_vals,
                     lcl  = (b - 1.96 * se) * iqr_vals,
                     ucl  = (b + 1.96 * se) * iqr_vals)

df_fat <- data.frame(term = factor(term_labels_fat, levels = rev(term_labels_fat)),
                     est  = b_fat * iqr_vals_fat,
                     lcl  = (b_fat - 1.96 * se_fat) * iqr_vals_fat,
                     ucl  = (b_fat + 1.96 * se_fat) * iqr_vals_fat)

# reduced models for each block
m_no_bmi <- update(model_discor, . ~ . - bmi)
m_no_chol <- update(model_discor, . ~ . - Total_Cholesterol)
m_no_hemo <- update(model_discor, . ~ . - dc_hemo_index)
m_no_mela <- update(model_discor, . ~ . - dc_mela_index)
m_no_optics <- update(model_discor, . ~ . - dc_hemo_index - dc_mela_index)

# bodyfat
m_no_bodyfat <- update(model_discor_fat, . ~ . - bodyfat)
m_no_chol_fat <- update(model_discor_fat, . ~ . - Total_Cholesterol)
m_no_hemo_fat <- update(model_discor_fat, . ~ . - dc_hemo_index)
m_no_mela_fat <- update(model_discor_fat, . ~ . - dc_mela_index)
m_no_optics_fat <- update(model_discor_fat, . ~ . - dc_hemo_index - dc_mela_index)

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

################ Export Study Cohort results for combined cohort host factors effects ################

dir.create(
  "./plots_skin/combined_cohorts_host_factors",
  recursive = TRUE, showWarnings = FALSE)

saveRDS(
  list(effects = df_bmi,
       blocks = df_block3[, c("block", "pr2")],
       iqr = setNames(
         as.numeric(iqr_vals[terms_host]),
         term_labels),
       n = nobs(model_discor)),
  file = "./plots_skin/combined_cohorts_host_factors/Study_cohort_host_factors.rds")

################ Export Study Cohort results for combined cohort host factors effects ################
                      
# bodyfat
df_block_fat <- data.frame(block = factor(c("Adiposity", "Lipid transport", "Hemoglobin", "Melanin"),
                                      levels = rev(c("Adiposity", "Lipid transport", "Hemoglobin", "Melanin"))),
                           pr2 = c(block_pr2(model_discor_fat, m_no_bodyfat), 
                                   block_pr2(model_discor_fat, m_no_chol_fat), 
                                   block_pr2(model_discor_fat, m_no_hemo_fat), 
                                   block_pr2(model_discor_fat, m_no_mela_fat)))

df_block_fat$lab <- sprintf("%.3f", df_block_fat$pr2)

# 3 blocks
df_block3_fat <- data.frame(block = factor(c("Adiposity", "Lipid transport", "Optics"),
                                       levels = rev(c("Adiposity", "Lipid transport", "Optics"))),
                            pr2 = c(block_pr2(model_discor_fat, m_no_bodyfat), 
                                    block_pr2(model_discor_fat, m_no_chol_fat), 
                                    block_pr2(model_discor_fat, m_no_optics_fat)))

df_block3_fat$lab <- sprintf("%.3f", df_block3_fat$pr2)

df_block3_fat[1,3] = c("<0.001")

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
  xlim(-50, 50) +
  base_theme_nc

ggsave("./plots_skin/meta_host_factors_forest_bmi.png", p_forest,
       width = 85, height = 60, units = "mm", dpi = 600) 

p_forest_fat =
  ggplot(df_fat, aes(x = est, y = term)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey65") +
  geom_errorbarh(aes(xmin = lcl, xmax = ucl), height = 0.15, size = 0.7) +
  geom_point(size = 2.8) +
  labs(x = "Adjusted change in mismatch per IQR increase",
       y = NULL) +
  xlim(-50, 50) +
  base_theme_nc

ggsave("./plots_skin/meta_host_factors_forest_bodyfat.png", p_forest_fat,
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
  xlim(0, 0.1) +
  base_theme_nc
  
ggsave("./plots_skin/meta_host_factors_block3_bmi.png", p_block3,
       width = 85, height = 60, units = "mm", dpi = 600)   
    
p_block3_fat =
  ggplot(df_block3_fat, aes(x = pr2, y = block)) +
  geom_col(width = 0.6, fill = "grey65") +
  geom_text(aes(label = lab), hjust = -0.1, size = 2.3, family = "Helvetica") +
  scale_y_discrete(
    labels = c("Adiposity" = "Adiposity:
               bodyfat",
               "Lipid transport" = "Lipid transport proxy:
               total cholesterol",
               "Optics" = "Skin/readout indices:
               hemoglobin + melanin")) +
  scale_x_continuous(
    limits = c(0, max(df_block3_fat$pr2) * 1.25),
    expand = c(0, 0)) +
  labs(x = expression("Block partial " * R^2), y = NULL) +
  xlim(0, 0.1) +
  base_theme_nc

ggsave("./plots_skin/meta_host_factors_block3_bodyfat.png", p_block3_fat,
       width = 85, height = 60, units = "mm", dpi = 600)   

############################################ Plotting ############################################

################ Non-lycopene sensitivity: supplementary table ################
# Check the sample and calculate alternative host-factor estimates
# Confirm identical participants and row order in all compared models.
models_check_nonL <- list(model_basic_lycopene,
                          model_basic_nonL,
                          model_comp_lycopene,
                          model_comp_nonL,
                          model_discor,
                          model_discor_nonL)

# HC3 standard errors for the alternative host-factor model.
V_nonL <- sandwich::vcovHC(model_discor_nonL, type = "HC3")

b_nonL <- coef(model_discor_nonL)[terms_host]
se_nonL <- sqrt(diag(V_nonL))[terms_host]

# Reuse the original IQR values so effect sizes are directly comparable.
df_nonL <- data.frame(term = factor(term_labels, levels = rev(term_labels)),
                      est = b_nonL * iqr_vals[terms_host],
                      lcl = (b_nonL - 1.96 * se_nonL) * iqr_vals[terms_host],
                      ucl = (b_nonL + 1.96 * se_nonL) * iqr_vals[terms_host])

# Calculate alternative block partial \(R^2\)
# Drop the same three blocks used in the primary analysis.
m_no_bmi_nonL <- update(model_discor_nonL, . ~ . - bmi)
m_no_chol_nonL <- update(model_discor_nonL, . ~ . - Total_Cholesterol)
m_no_optics_nonL <- update(model_discor_nonL, . ~ . - dc_hemo_index - dc_mela_index)

df_block3_nonL <- data.frame(block = df_block3$block,
                             pr2 = c(block_pr2(model_discor_nonL, m_no_bmi_nonL),
                                     block_pr2(model_discor_nonL, m_no_chol_nonL),
                                     block_pr2(model_discor_nonL, m_no_optics_nonL)))
# Assemble and export one table
# Calibration statistics: both models in each pair have measured skin
# as the outcome. RMSE here is in-sample, not cross-validated.
fit_stats_nonL <- function(m) {
  s <- summary(m)
  c(n = nobs(m),
    R2 = s$r.squared,
    Adjusted_R2 = s$adj.r.squared,
    RMSE_in_sample = sqrt(mean(residuals(m)^2)),
    AIC = AIC(m))}
    
# Format one primary-versus-alternative calibration comparison.
fit_rows_nonL <- function(primary_model, alternative_model, section_name) {
  p <- fit_stats_nonL(primary_model)
  a <- fit_stats_nonL(alternative_model)
  
  data.frame(
    section = section_name,
    measure = names(p),
    primary = ifelse(
      names(p) == "n",
      sprintf("%.0f", p),
      sprintf("%.3f", p)
    ),
    non_lycopene = ifelse(
      names(a) == "n",
      sprintf("%.0f", a),
      sprintf("%.3f", a)
    ),
    row.names = NULL
  )
}

format_pr2_nonL <- function(x) {
  ifelse(x < 0.001, "<0.001", sprintf("%.3f", x))
}

supp_nonL_table <- rbind(
  
  # Simple calibration: total + fraction versus non-lycopene total.
  fit_rows_nonL(
    model_basic_lycopene,
    model_basic_nonL,
    "Plasma-only calibration (Basic + Lycopene Model)"
  ),
  
  # Research calibration: retain all other covariates.
  fit_rows_nonL(
    model_comp_lycopene,
    model_comp_nonL,
    "Covariate-adjusted calibration (Research + Lycopene)"
  ),
  
  # Same host-factor regression applied to each mismatch definition.
  data.frame(
    section = "Host association per IQR: estimate (95% CI)",
    measure = as.character(df_bmi$term),
    primary = sprintf(
      "%.2f (%.2f, %.2f)",
      df_bmi$est, df_bmi$lcl, df_bmi$ucl
    ),
    non_lycopene = sprintf(
      "%.2f (%.2f, %.2f)",
      df_nonL$est, df_nonL$lcl, df_nonL$ucl
    )
  ),
  
  # Conditional block contributions to the corresponding mismatch.
  data.frame(
    section = "Block partial R2",
    measure = as.character(df_block3$block),
    primary = format_pr2_nonL(df_block3$pr2),
    non_lycopene = format_pr2_nonL(df_block3_nonL$pr2)
  )
)

print(supp_nonL_table, row.names = FALSE)

dir.create("./plots_skin", recursive = TRUE, showWarnings = FALSE)

write.csv(
  supp_nonL_table,
  "./plots_skin/SuppTable_nonL_sensitivity.csv",
  row.names = FALSE
)

# Retain full-precision objects for subsequent inspection or plotting.
saveRDS(
  list(
    supplementary_table = supp_nonL_table,
    calibration_models = list(
      primary_simple = model_basic_lycopene,
      alternative_simple = model_basic_nonL,
      primary_research = model_comp_lycopene,
      alternative_research = model_comp_nonL
    ),
    host_effects_primary = df_bmi,
    host_effects_nonL = df_nonL,
    block_partial_R2_primary = df_block3,
    block_partial_R2_nonL = df_block3_nonL
  ),
  "./plots_skin/nonL_sensitivity_results.rds"
)

# Run from your project directory.
nonL_results <- readRDS("./plots_skin/nonL_sensitivity_results.rds")

# Inspect the saved components.
names(nonL_results)
str(nonL_results, max.level = 1)

########################## Discordance is ancestry-structured and partially genetically influenced ####################

# residulize the discordance
model_discor_norace <- lm(discordance ~ bmi + Total_Cholesterol + dc_hemo_index + dc_mela_index + age + sex_screening, 
                          data = meta)

meta$discordance_resid = resid(model_discor_norace)

# get the MDS info to the metq dataset
mds = read.table("./PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_MDS.mds", sep = "", header = T)
head(mds)
names(mds) = c("FID", "Sample.ID", "SOL", "C1", "C2", "C3", "C4", "C5", "C6")

meta$Sample.ID = paste0("PA", meta$participant_id)
meta_mds = merge(meta, mds, by = "Sample.ID", all.x = T)
table(meta_mds$race_ethn)

model_test6 <- lm(discordance_resid ~ C1 + C2 + C3 + C4 + C5 +C6, 
                 data = meta_mds)
summary(model_test6)

model_test2 <- lm(discordance_resid ~ C1 + C2, 
                  data = meta_mds)
summary(model_test2)

summary(model_test2)$r.squared


# plotting
library(ggplot2)

base_theme_nc <- theme_classic() +
  theme(text = element_text(family = "Helvetica", size = 8),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 7, color = "black"),
        plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
        legend.position = c(0.8, 0.3),
        #legend.justification = c("right", "top"),
        legend.direction = "vertical",
        legend.key.size = unit(3, "mm"),
        legend.spacing.y = unit(3, "mm"),
        legend.text = element_text(size = 7),
        legend.title = element_text(size = 7),
        legend.background = element_rect(fill = NA, color = NA),
        legend.box.background = element_rect(fill = NA, color = NA),
        plot.margin = margin(t = 4, r = 6, b = 4, l = 6, unit = "pt"),
        panel.border = element_blank())

# enhance the gradiant
q <- quantile(meta_mds$discordance_resid, c(0.05, 0.95), na.rm = TRUE)
meta_mds$disc_plot <- pmax(pmin(meta_mds$discordance_resid, q[2]), q[1])

p_mds =
ggplot(meta_mds, aes(x = C1, y = C2, color = disc_plot)) +
  geom_point(size = 3, alpha = 0.85, shape = 18) +
  scale_color_gradient2(low = "#2166AC",
                        mid = "white",
                        high = "#B2182B",
                        midpoint = 0,
                        limits = c(q[1], q[2]),
                        oob = scales::squish) +
  labs(x = "Genetic ancestry (MDS1)",
       y = "Genetic ancestry (MDS2)",
       color = "Discordance\n(residual)") +
  base_theme_nc

ggsave("./plots_skin/meta_discordance_mds12.png", p_mds,
       width = 85, height = 60, units = "mm", dpi = 600) 

# race_ethn
p_mds_race = 
ggplot(meta_mds, aes(x = C1, y = C2, color = RaceEthnicity)) +
  geom_point(size = 3, alpha = 0.85, shape = 18) +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = "Genetic ancestry (MDS1)",
       y = "Genetic ancestry (MDS2)",
       color = "Race_Ethnicity") +
  base_theme_nc

ggsave("./plots_skin/meta_discordance_mds12_race.png", p_mds_race,
       width = 85, height = 60, units = "mm", dpi = 600)

#################################### output file for heritability and GWAS analysis ####################################

# get the IID and FID from previous used file, FID originally are from .fam files of the genotyping data
para = read.delim("./supporting_files/phenotype_from_Aim1datafile_skincarotenoid.txt", header = T)
names(para)

meta$IID = meta$Sample.ID
meta$race_ethn_mds = meta$race_ethn
meta[meta$IID == "PA1100",]$race_ethn_mds = "1"
meta[meta$IID == "PA1014",]$race_ethn_mds = "1"
meta[meta$IID == "PA1003",]$race_ethn_mds = "2"
meta[meta$IID == "PA2029",]$race_ethn_mds = "2"
meta[meta$IID == "PA1070",]$race_ethn_mds = "4"
meta[meta$IID == "PA2085",]$race_ethn_mds = "4"

meta_p = merge(meta, para[, c("IID", "FID")], by = "IID", all.y = T)

write.table(meta_p[, c("FID", "IID", "discordance_resid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_discordance_resid.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(meta_p[, c("FID", "IID", "discordance")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_discordance.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)


write.table(meta_p[meta_p$race_ethn == 1,][, c("FID", "IID", "discordance_resid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_discordance_resid_race_ethn_mds1.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(meta_p[meta_p$race_ethn == 2,][, c("FID", "IID", "discordance_resid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_discordance_resid_race_ethn_mds2.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(meta_p[meta_p$race_ethn == 3,][, c("FID", "IID", "discordance_resid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_discordance_resid_race_ethn_mds3.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

write.table(meta_p[meta_p$race_ethn == 4,][, c("FID", "IID", "discordance_resid")], 
            "./supporting_files/phenotype_from_Aim1datafile_skincarotenoid_discordance_resid_race_ethn_mds4.txt",
            sep = "\t", quote = F, row.names = F, col.names = T)

