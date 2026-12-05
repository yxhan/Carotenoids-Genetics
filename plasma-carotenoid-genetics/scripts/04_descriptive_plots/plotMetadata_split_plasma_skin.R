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

#c("1-Non-Hispanic Black", "2-Asian", "3-Non-Hispanic White", "4-Hispanic")
meta$Race_Ethnicity = c("1-Non-Hispanic Black")
meta[meta$race_ethn == 2,]$Race_Ethnicity = c("2-Asian")
meta[meta$race_ethn == 3,]$Race_Ethnicity = c("3-Non-Hispanic White")
meta[meta$race_ethn == 4,]$Race_Ethnicity = c("4-Hispanic")

table(meta$Race_Ethnicity)

meta$RaceEthnicity = c("Non-Hispanic Black (1)")
meta[meta$race_ethn == 2,]$RaceEthnicity = c("Asian (2)")
meta[meta$race_ethn == 3,]$RaceEthnicity = c("Non-Hispanic White (3)")
meta[meta$race_ethn == 4,]$RaceEthnicity = c("Hispanic (4)")

table(meta$RaceEthnicity)

# log2 transformation
meta$uptakecarotenoid =  meta$serumcarotenoid - meta$skincarotenoid
meta$log2_uptakecarotenoid = log2(meta$serumcarotenoid) - log2(meta$skincarotenoid)
meta$log2_serumcarotenoid = log2(meta$serumcarotenoid)
meta$log2_skincarotenoid = log2(meta$skincarotenoid)
meta$log2_serumcarotenoid = log2(meta$serumcarotenoid_mcg.dL)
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

## exploring and plotting
ggplot(meta, aes(log2_serumcarotenoid)) +
  geom_histogram(bins = 50, color = "black", fill = "light grey") +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "none") +
  scale_fill_brewer() +
  labs(x = "log2_serumcarotenoid", y = "Count",
       title = "log2_serumcarotenoid Distribution") +
  facet_wrap(~race_ethn)

#ggsave("./plots/meta_log2_serumcarotenoid_hist.png")

ggplot(meta, aes(log2_skincarotenoid)) +
  geom_histogram(bins = 50, color = "black", fill = "light grey") +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "none") +
  scale_fill_brewer() +
  labs(x = "log2_skincarotenoid", y = "Count",
       title = "log2_skincarotenoid Distribution")

#ggsave("./plots/meta_log2_skincarotenoid_hist.png")

################################################################################
## race
race = as.data.frame(table(meta$race_ethn))
names(race) = c("race", "count")
race$race_ethn = c("1-Non-Hispanic Black", "2-Asian", "3-Non-Hispanic White", "4-Hispanic")
library(ggrepel)

ggplot(race, aes(race_ethn, count,  fill = race)) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 28),
        axis.text = element_text(size = 24),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "none") +
  scale_colour_manual(values = c("grey1", "green2", "red3", "coral4"),
                      labels = c("1-Non-Hispanic Black", "2-Asian",
                                 "3-Non-Hispanic White", "4-Hispanic"),
                      name = "Race_Ethnicity Group") +
  scale_fill_viridis_d() +
  xlab("Race_Ethnicity") +
  ylab("Count")
  #ggtitle("Race_Ethnicity Count")

#ggsave("./plots/meta_race_count_bar.png")

## race & sex
race.1 = as.data.frame(table(meta[meta$sex_screening == "1",]$race_ethn))
names(race.1) = c("race", "count")
race.1$sex = c("M")
race.1$race_ethn = c("Non-Hispanic Black", "Asian", "Non-Hispanic White", "Hispanic")

race.2 = as.data.frame(table(meta[meta$sex_screening == "2",]$race_ethn))
names(race.2) = c("race", "count")
race.2$sex = c("F")
race.2$race_ethn = c("Non-Hispanic Black", "Asian", "Non-Hispanic White", "Hispanic")

race.all = rbind(race.1, race.2)
names(race.all) = c("race", "count", "Sex", "race_ethn")

ggplot(race.all, aes(x = "", y = count,  fill = race_ethn, color = Sex)) +
  #geom_bar(stat="identity", position="stack", width = 0.35, alpha = 1) +
  geom_col(color = NA) +
  coord_polar(theta = "y") +
  geom_text(aes(label = count), position = position_stack(vjust = 0.5), size = 6) +
  theme_classic() +
  theme(axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        axis.line = element_blank(),
        panel.grid = element_blank(),
        text = element_text(size = 30),
        plot.title = element_text(size = 30, hjust = 0.5)) +
        #legend.position = c(0.85, 0.8))
  scale_fill_viridis_d(name = "Race & Ethnicity")

#ggsave("./plots/meta_race_sex_count_pie.png")

## age
ggplot(meta, aes(as.character(participant_id), age, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  #scale_fill_brewer(name = "Race_Ethnicity") +
  labs(x = "ID", y = "Age")

#ggsave("./plots/meta_age_bar.png")

ggplot(meta, aes(age)) +
  geom_histogram(bins = 100, color = "black", fill = "light grey") +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "none") +
  scale_fill_brewer() +
  labs(x = "Age", y = "Count", title = "Age Distribution")

#ggsave("./plots/meta_age_hist.png")

# age difference between groups
anova = aov(age ~ race_ethn, data = meta)
summary(anova)

t.test(meta[meta$race_ethn == "1",]$age, meta[meta$race_ethn == "2",]$age, paired = F)
t.test(meta[meta$race_ethn == "1",]$age, meta[meta$race_ethn == "3",]$age, paired = F)
t.test(meta[meta$race_ethn == "1",]$age, meta[meta$race_ethn == "4",]$age, paired = F)
t.test(meta[meta$race_ethn == "2",]$age, meta[meta$race_ethn == "3",]$age, paired = F)
t.test(meta[meta$race_ethn == "2",]$age, meta[meta$race_ethn == "4",]$age, paired = F)
t.test(meta[meta$race_ethn == "3",]$age, meta[meta$race_ethn == "4",]$age, paired = F)

ggplot(meta, aes(x = age, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.7, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 32),
        legend.text = element_text(size = 28),
        legend.position = c(0.7, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  labs(x = "Age", y = "Density") +
  annotate(geom="text", size = 6, x=45, y=0.05, label="Welch's Two-Samples t-test
           1 vs 3 p-value = 0.02403
           1 vs 4 p-value = 0.0007185
           2 vs 3 p-value = 0.00202
           2 vs 4 p-value = 0.006691
           3 vs 4 p-value = 4.196e-07")

#ggsave("./plots/meta_age_density.png")

base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.position = "none",#c(0.8, 1),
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

p_age <-
  ggplot(meta, aes(x = age,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = "Age", y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=50, y=0.06, size = 2.5, label = "Welch's Two-Samples t-test
  1 vs 3 p-value = 0.0240
  1 vs 4 p-value = 0.0007
  2 vs 3 p-value = 0.0020
  2 vs 4 p-value = 0.0067
  3 vs 4 p-value = 4.196e-07")

ggsave("./plots/meta_age_skin.png", p_age,
       width = 85, height = 60, units = "mm", dpi = 600)

## BMI
ggplot(meta, aes(as.character(participant_id), bmi, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "BMI")

#ggsave("./plots/meta_bmi_bar.png")

# BMI difference between groups
anova = aov(bmi ~ race_ethn, data = meta)
summary(anova)

t.test(meta[meta$race_ethn == "1",]$bmi, meta[meta$race_ethn == "2",]$bmi, paired = F)
t.test(meta[meta$race_ethn == "1",]$bmi, meta[meta$race_ethn == "3",]$bmi, paired = F)
t.test(meta[meta$race_ethn == "1",]$bmi, meta[meta$race_ethn == "4",]$bmi, paired = F)
t.test(meta[meta$race_ethn == "2",]$bmi, meta[meta$race_ethn == "3",]$bmi, paired = F)
t.test(meta[meta$race_ethn == "2",]$bmi, meta[meta$race_ethn == "4",]$bmi, paired = F)
t.test(meta[meta$race_ethn == "3",]$bmi, meta[meta$race_ethn == "4",]$bmi, paired = F)

ggplot(meta, aes(x = bmi, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.7, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 32),
        legend.text = element_text(size = 26),
        legend.position = c(0.75, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  labs(x = "BMI", y = "Density") +
  annotate(geom="text", size = 6, x=30, y=0.06, label="Welch's Two-Samples t-test
           1 vs 2 p-value = 2.465e-07
           1 vs 3 p-value = 0.0131
           2 vs 3 p-value = 0.001719
           2 vs 4 p-value = 0.01863")

#ggsave("./plots/meta_bmi_density.png")

p_bmi <-
  ggplot(meta, aes(x = bmi,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = "BMI", y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=30, y=0.1, size = 2.5,
           label = "Welch's Two-Samples t-test
           1 vs 2 p-value = 2.465e-07
           1 vs 3 p-value = 0.0131
           2 vs 3 p-value = 0.0017
           2 vs 4 p-value = 0.0186")

ggsave("./plots/meta_bmi_skin.png", p_bmi,
       width = 85, height = 60, units = "mm", dpi = 600)

## bodyfat
ggplot(meta, aes(as.character(participant_id), bodyfat, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "Body Fat")

#ggsave("./plots/meta_bodyfat_bar.png")

# bodyfat difference between groups
t.test(meta[meta$race_ethn == "1",]$bodyfat, meta[meta$race_ethn == "2",]$bodyfat, paired = F)
t.test(meta[meta$race_ethn == "1",]$bodyfat, meta[meta$race_ethn == "3",]$bodyfat, paired = F)
t.test(meta[meta$race_ethn == "1",]$bodyfat, meta[meta$race_ethn == "4",]$bodyfat, paired = F)
t.test(meta[meta$race_ethn == "2",]$bodyfat, meta[meta$race_ethn == "3",]$bodyfat, paired = F)
t.test(meta[meta$race_ethn == "2",]$bodyfat, meta[meta$race_ethn == "4",]$bodyfat, paired = F)
t.test(meta[meta$race_ethn == "3",]$bodyfat, meta[meta$race_ethn == "4",]$bodyfat, paired = F)

ggplot(meta, aes(x = bodyfat, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.7, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 32),
        legend.text = element_text(size = 22),
        legend.position = c(0.25, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  labs(x = "Body Fat", y = "Density") +
  annotate(geom="text", size = 6, x=15, y=0.035, label="Welch's Two-Samples t-test
           1 vs 2 p-value = 0.0004661
           1 vs 3 p-value = 0.041")

#ggsave("./plots/meta_bodyfat_density.png")

base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.position = "none", #c(0.25, 1.075),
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

p_bodyfat <-
  ggplot(meta, aes(x = bodyfat,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = "Body Fat", y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=25, y=0.01, size = 2.5,
           label = "Welch's Two-Samples t-test\n1 vs 2 p-value = 0.0005\n1 vs 3 p-value = 0.0410")

ggsave("./plots/meta_bodyfat_skin.png", p_bodyfat,
       width = 85, height = 60, units = "mm", dpi = 600)

## skincarotenoid
ggplot(meta, aes(as.character(participant_id), skincarotenoid, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "Skin Carotenoid")

#ggsave("./plots/meta_skincarotenoid_bar.png")

# skincarotenoid difference between groups
anova = aov(skincarotenoid ~ race_ethn, data = meta)
summary(anova)

t.test(meta[meta$race_ethn == "1",]$skincarotenoid, meta[meta$race_ethn == "2",]$skincarotenoid, paired = F)
t.test(meta[meta$race_ethn == "1",]$skincarotenoid, meta[meta$race_ethn == "3",]$skincarotenoid, paired = F)
t.test(meta[meta$race_ethn == "1",]$skincarotenoid, meta[meta$race_ethn == "4",]$skincarotenoid, paired = F)
t.test(meta[meta$race_ethn == "2",]$skincarotenoid, meta[meta$race_ethn == "3",]$skincarotenoid, paired = F)
t.test(meta[meta$race_ethn == "2",]$skincarotenoid, meta[meta$race_ethn == "4",]$skincarotenoid, paired = F)
t.test(meta[meta$race_ethn == "3",]$skincarotenoid, meta[meta$race_ethn == "4",]$skincarotenoid, paired = F)

ggplot(meta, aes(x = skincarotenoid, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.7, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 36),
        axis.text.y = element_text(size = 36),
        axis.title = element_text(size = 36),
        text = element_text(size = 36),
        legend.text = element_text(size = 36),
        legend.position = c(0.75, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  labs(x = "Skin Carotenoid Score", y = "Density") +
       #title = "Skin Carotenoid Density by Race_Ethnicity") +
  annotate(geom="text", size = 12, x=520, y=0.0035, label="Welch's Two-Samples t-test
    1 vs 2 p-value = 0.001
    2 vs 3 p-value = 0.011
    2 vs 4 p-value = 0.013")

#ggsave("./plots/meta_skincarotenoid_density.png")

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

p_skin <-
  ggplot(meta, aes(x = skincarotenoid,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = "Skin Carotenoid Score", y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=320, y=0.001, size = 2.5,
           label = "Welch's Two-Samples t-test\n1 vs 2 p-value = 0.0015\n2 vs 3 p-value = 0.0111\n2 vs 4 p-value = 0.0135")

ggsave("./plots/meta_skincarotenoid_skin.png", p_skin,
       width = 85, height = 60, units = "mm", dpi = 600)

## serumcarotenoid
ggplot(meta, aes(as.character(participant_id), serumcarotenoid, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "Serum Carotenoid")

#ggsave("./plots/meta_serumcarotenoid_bar.png")

# serumcarotenoid difference between groups
t.test(meta[meta$race_ethn == "1",]$serumcarotenoid, meta[meta$race_ethn == "2",]$serumcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "1",]$serumcarotenoid, meta[meta$race_ethn == "3",]$serumcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "1",]$serumcarotenoid, meta[meta$race_ethn == "4",]$serumcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "2",]$serumcarotenoid, meta[meta$race_ethn == "3",]$serumcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "2",]$serumcarotenoid, meta[meta$race_ethn == "4",]$serumcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "3",]$serumcarotenoid, meta[meta$race_ethn == "4",]$serumcarotenoid, paired = F)

ggplot(meta, aes(x = serumcarotenoid, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = c(0.755, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "Serum Carotenoid", y = "Density") +
  annotate(geom="text", size = 8, x=300, y=0.008, label="Welch's Two-Samples t-test
           1 vs 2 p-value = 0.01472")

#ggsave("./plots/meta_serumcarotenoid_density.png")

# log2_serumcarotenoid difference between groupslog2_serumcarotenoid
anova = aov(log2_serumcarotenoid ~ race_ethn, data = meta)
summary(anova)

t.test(meta[meta$race_ethn == "1",]$log2_serumcarotenoid, meta[meta$race_ethn == "2",]$log2_serumcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_serumcarotenoid, meta[meta$race_ethn == "3",]$log2_serumcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_serumcarotenoid, meta[meta$race_ethn == "4",]$log2_serumcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_serumcarotenoid, meta[meta$race_ethn == "3",]$log2_serumcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_serumcarotenoid, meta[meta$race_ethn == "4",]$log2_serumcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "3",]$log2_serumcarotenoid, meta[meta$race_ethn == "4",]$log2_serumcarotenoid, paired = F)

ggplot(meta, aes(x = log2_serumcarotenoid, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.7, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 36),
        axis.text.y = element_text(size = 36),
        axis.title = element_text(size = 36),
        text = element_text(size = 36),
        legend.text = element_text(size = 36),
        legend.position = c(0.75, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  labs(x = "Log2 Scaled Plasma Carotenoid Concentration (mcg/dL)",
       y = "Density") +
       #title = "Scaled Serum Carotenoid Density") +
  annotate(geom="text", size=12, x=7.95, y=0.65, label="Welch's Two-Samples t-test
    1 vs 2 p-value = 0.021")

#ggsave("./plots/meta_log2serumcarotenoid_density.png")

base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.position = c(0.8, 1.05),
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

p_log2_serum =
ggplot(meta, aes(x = log2_serumcarotenoid,
                 color = factor(RaceEthnicity),
                 fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = expression(Log[2]~"Plasma Carotenoid Concentration (mcg/dL)"),
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=7, y=0.15, size = 2.5,
  label="Welch's Two-Samples t-test
    1 vs 2 p-value = 0.021")

ggsave("./plots/meta_log2serumcarotenoid_density_plasma.png", p_log2_serum,
       width = 85, height = 60, units = "mm", dpi = 600)

## Total_Lycopene
ggplot(meta, aes(as.character(participant_id), Total_Lycopene, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "Total Lycopene")

ggsave("./plots/meta_Total_Lycopene_bar.png")


# Total_Lycopene difference between groups
t.test(meta[meta$race_ethn == "1",]$Total_Lycopene, meta[meta$race_ethn == "2",]$Total_Lycopene, paired = F)
t.test(meta[meta$race_ethn == "1",]$Total_Lycopene, meta[meta$race_ethn == "3",]$Total_Lycopene, paired = F)
t.test(meta[meta$race_ethn == "1",]$Total_Lycopene, meta[meta$race_ethn == "4",]$Total_Lycopene, paired = F)
t.test(meta[meta$race_ethn == "2",]$Total_Lycopene, meta[meta$race_ethn == "3",]$Total_Lycopene, paired = F)
t.test(meta[meta$race_ethn == "2",]$Total_Lycopene, meta[meta$race_ethn == "4",]$Total_Lycopene, paired = F)
t.test(meta[meta$race_ethn == "3",]$Total_Lycopene, meta[meta$race_ethn == "4",]$Total_Lycopene, paired = F)

ggplot(meta, aes(x = SerumTotal_beta_Carotene_mcg.dL, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = c(0.755, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "Total Lycopene", y = "Density") +
  annotate(geom="text", size = 6, x=77.5, y=0.02, label="Welch's Two-Samples t-test
       1 vs 4 p-value = 0.01427
       3 vs 4 p-value = 0.004045")

ggsave("./plots/meta_Total_Lycopene_density.png")

# log2_SerumTotal_Lycopene difference between groups
anova = aov(log2_SerumTotal_Lycopene ~ race_ethn, data = meta)
summary(anova)

t.test(meta[meta$race_ethn == "1",]$log2_SerumTotal_Lycopene, meta[meta$race_ethn == "2",]$log2_SerumTotal_Lycopene, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_SerumTotal_Lycopene, meta[meta$race_ethn == "3",]$log2_SerumTotal_Lycopene, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_SerumTotal_Lycopene, meta[meta$race_ethn == "4",]$log2_SerumTotal_Lycopene, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_SerumTotal_Lycopene, meta[meta$race_ethn == "3",]$log2_SerumTotal_Lycopene, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_SerumTotal_Lycopene, meta[meta$race_ethn == "4",]$log2_SerumTotal_Lycopene, paired = F)
t.test(meta[meta$race_ethn == "3",]$log2_SerumTotal_Lycopene, meta[meta$race_ethn == "4",]$log2_SerumTotal_Lycopene, paired = F)

ggplot(meta, aes(x = log2_SerumTotal_Lycopene, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.7, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 28),
        legend.text = element_text(size = 28),
        legend.position = "none") +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  labs(x = "Log2 Scaled Plasma Lycopene Concentration (mcg/dL)",
       y = "Density") +
  annotate(geom="text", size = 8, x=4.5, y=0.7, label="Welch's Two-Samples t-test
    1 vs 4 p-value = 0.031
    2 vs 3 p-value = 0.029
    3 vs 4 p-value = 0.012")

#ggsave("./plots/meta_log2_SerumTotal_Lycopene_density.png")

base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.position = "none",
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

p_log2_Lycopene =
  ggplot(meta, aes(x = log2_SerumTotal_Lycopene,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = expression(Log[2]~"Plasma Lycopene Concentration (mcg/dL)"),
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=5.5, y=0.15, size = 2.5,
           label="Welch's Two-Samples t-test
  1 vs 4 p-value = 0.031
  2 vs 3 p-value = 0.029
  3 vs 4 p-value = 0.012")

ggsave("./plots/meta_log2_SerumTotal_Lycopene_density_plasma.png", p_log2_Lycopene,
       width = 85, height = 60, units = "mm", dpi = 600)

## alpha_Carotene
ggplot(meta, aes(as.character(participant_id), alpha_Carotene, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "alpha Carotene")

ggsave("./plots/meta_alpha_Carotene_bar.png")

# alpha_Carotene difference between groups
t.test(meta[meta$race_ethn == "1",]$alpha_Carotene, meta[meta$race_ethn == "2",]$alpha_Carotene, paired = F)
t.test(meta[meta$race_ethn == "1",]$alpha_Carotene, meta[meta$race_ethn == "3",]$alpha_Carotene, paired = F)
t.test(meta[meta$race_ethn == "1",]$alpha_Carotene, meta[meta$race_ethn == "4",]$alpha_Carotene, paired = F)
t.test(meta[meta$race_ethn == "2",]$alpha_Carotene, meta[meta$race_ethn == "3",]$alpha_Carotene, paired = F)
t.test(meta[meta$race_ethn == "2",]$alpha_Carotene, meta[meta$race_ethn == "4",]$alpha_Carotene, paired = F)
t.test(meta[meta$race_ethn == "3",]$alpha_Carotene, meta[meta$race_ethn == "4",]$alpha_Carotene, paired = F)

ggplot(meta, aes(x = alpha_Carotene, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = c(0.755, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "alpha Carotene", y = "Density") +
  annotate(geom="text", size = 6, x=55, y=0.10, label="Welch's Two-Samples t-test
       1 vs 2 p-value = 0.006679
       1 vs 3 p-value = 0.002352")

ggsave("./plots/meta_alpha_Carotene_density.png")


# log2_Serumalpha_Carotene difference between groups
anova = aov(log2_Serumalpha_Carotene ~ race_ethn, data = meta)
summary(anova)

t.test(meta[meta$race_ethn == "1",]$log2_Serumalpha_Carotene, meta[meta$race_ethn == "2",]$log2_Serumalpha_Carotene, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_Serumalpha_Carotene, meta[meta$race_ethn == "3",]$log2_Serumalpha_Carotene, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_Serumalpha_Carotene, meta[meta$race_ethn == "4",]$log2_Serumalpha_Carotene, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_Serumalpha_Carotene, meta[meta$race_ethn == "3",]$log2_Serumalpha_Carotene, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_Serumalpha_Carotene, meta[meta$race_ethn == "4",]$log2_Serumalpha_Carotene, paired = F)
t.test(meta[meta$race_ethn == "3",]$log2_Serumalpha_Carotene, meta[meta$race_ethn == "4",]$log2_Serumalpha_Carotene, paired = F)

ggplot(meta, aes(x = log2_Serumalpha_Carotene, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.7, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 28),
        legend.text = element_text(size = 28),
        legend.position = c(0.755, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  labs(x = "Log2 Scaled Plasma alpha-Carotene Concentration (mcg/dL)",
       y = "Density") +
  annotate(geom="text", size = 8, x=5, y=0.425, label="Welch's Two-Samples t-test
    1 vs 2 p-value = 8.677e-05
    1 vs 3 p-value = 0.000209")

ggsave("./plots/meta_log2_Serumalpha_Carotene_density.png")

p_log2_alpha_Carotene =
  ggplot(meta, aes(x = log2_Serumalpha_Carotene,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = expression(Log[2]~"Plasma"~alpha*"-Carotene Concentration (mcg/dL)"),
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=3, y=0.1, size = 2.5,
           label="Welch's Two-Samples t-test
  1 vs 2 p-value = 8.677e-05
  1 vs 3 p-value = 0.000209")

ggsave("./plots/meta_log2_SerumTotal_alpha_Carotene_density_plasma.png", p_log2_alpha_Carotene,
       width = 85, height = 60, units = "mm", dpi = 600)

## Total_beta_Carotene
ggplot(meta, aes(as.character(participant_id), Total_beta_Carotene, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "Total beta Carotene")

ggsave("./plots/meta_Total_beta_Carotene_bar.png")

# Total_beta_Carotene difference between groups
t.test(meta[meta$race_ethn == "1",]$Total_beta_Carotene, meta[meta$race_ethn == "2",]$Total_beta_Carotene, paired = F)
t.test(meta[meta$race_ethn == "1",]$Total_beta_Carotene, meta[meta$race_ethn == "3",]$Total_beta_Carotene, paired = F)
t.test(meta[meta$race_ethn == "1",]$Total_beta_Carotene, meta[meta$race_ethn == "4",]$Total_beta_Carotene, paired = F)
t.test(meta[meta$race_ethn == "2",]$Total_beta_Carotene, meta[meta$race_ethn == "3",]$Total_beta_Carotene, paired = F)
t.test(meta[meta$race_ethn == "2",]$Total_beta_Carotene, meta[meta$race_ethn == "4",]$Total_beta_Carotene, paired = F)
t.test(meta[meta$race_ethn == "3",]$Total_beta_Carotene, meta[meta$race_ethn == "4",]$Total_beta_Carotene, paired = F)

ggplot(meta, aes(x = Total_beta_Carotene, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 26, hjust = 0.5),
        legend.position = c(0.755, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "Total beta Carotene", y = "Density") +
  annotate(geom="text", size = 6, x=150, y=0.02, label="Welch's Two-Samples t-test
       1 vs 2 p-value = 0.008598")

ggsave("./plots/meta_Total_beta_Carotene_density.png")

# log2_SerumTotal_beta_Carotene difference between groups
anova = aov(log2_SerumTotal_beta_Carotene ~ race_ethn, data = meta)
summary(anova)

t.test(meta[meta$race_ethn == "1",]$log2_SerumTotal_beta_Carotene, meta[meta$race_ethn == "2",]$log2_SerumTotal_beta_Carotene, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_SerumTotal_beta_Carotene, meta[meta$race_ethn == "3",]$log2_SerumTotal_beta_Carotene, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_SerumTotal_beta_Carotene, meta[meta$race_ethn == "4",]$log2_SerumTotal_beta_Carotene, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_SerumTotal_beta_Carotene, meta[meta$race_ethn == "3",]$log2_SerumTotal_beta_Carotene, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_SerumTotal_beta_Carotene, meta[meta$race_ethn == "4",]$log2_SerumTotal_beta_Carotene, paired = F)
t.test(meta[meta$race_ethn == "3",]$log2_SerumTotal_beta_Carotene, meta[meta$race_ethn == "4",]$log2_SerumTotal_beta_Carotene, paired = F)

ggplot(meta, aes(x = log2_SerumTotal_beta_Carotene, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.7, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 28),
        legend.text = element_text(size = 28),
        legend.position = "none") +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  labs(x = "Log2 Scaled Plasma beta-Carotene Concentration (mcg/dL)",
       y = "Density") +
  annotate(geom="text", size = 8, x=6.5, y=0.4, label="Welch's Two-Samples t-test
    1 vs 2 p-value = 0.003")

ggsave("./plots/meta_log2_SerumTotal_beta_Carotene_density.png")

p_log2_beta_Carotene =
  ggplot(meta, aes(x = log2_SerumTotal_beta_Carotene,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = expression(Log[2]~"Plasma"~beta*"-Carotene Concentration (mcg/dL)"),
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=4.75, y=0.05, size = 2.5,
           label="Welch's Two-Samples t-test
  1 vs 2 p-value = 0.003")

ggsave("./plots/meta_log2_SerumTotal_beta_Carotene_density_plasma.png", p_log2_beta_Carotene,
       width = 85, height = 60, units = "mm", dpi = 600)

## cryptoxanthin
ggplot(meta, aes(as.character(participant_id), cryptoxanthin, fill = factor(RaceEthnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "ID", y = "Cryptoxanthin")

ggsave("./plots/meta_cryptoxanthin_bar.png")

# cryptoxanthin difference between groups
t.test(meta[meta$race_ethn == "1",]$cryptoxanthin, meta[meta$race_ethn == "2",]$cryptoxanthin, paired = F)
t.test(meta[meta$race_ethn == "1",]$cryptoxanthin, meta[meta$race_ethn == "3",]$cryptoxanthin, paired = F)
t.test(meta[meta$race_ethn == "1",]$cryptoxanthin, meta[meta$race_ethn == "4",]$cryptoxanthin, paired = F)
t.test(meta[meta$race_ethn == "2",]$cryptoxanthin, meta[meta$race_ethn == "3",]$cryptoxanthin, paired = F)
t.test(meta[meta$race_ethn == "2",]$cryptoxanthin, meta[meta$race_ethn == "4",]$cryptoxanthin, paired = F)
t.test(meta[meta$race_ethn == "3",]$cryptoxanthin, meta[meta$race_ethn == "4",]$cryptoxanthin, paired = F)

ggplot(meta, aes(x = cryptoxanthin, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = c(0.755, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "Cryptoxanthin", y = "Density") +
  annotate(geom="text", size = 6, x=75, y=0.04, label="Welch's Two-Samples t-test
       1 vs 2 p-value = 0.001027
       2 vs 3 p-value = 0.005472
       2 vs 4 p-value = 0.0131")

ggsave("./plots/meta_cryptoxanthin_density.png")

# log2_Serumcryptoxanthin difference between groups
anova = aov(log2_Serumcryptoxanthin ~ race_ethn, data = meta)
summary(anova)

t.test(meta[meta$race_ethn == "1",]$log2_Serumcryptoxanthin, meta[meta$race_ethn == "2",]$log2_Serumcryptoxanthin, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_Serumcryptoxanthin, meta[meta$race_ethn == "3",]$log2_Serumcryptoxanthin, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_Serumcryptoxanthin, meta[meta$race_ethn == "4",]$log2_Serumcryptoxanthin, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_Serumcryptoxanthin, meta[meta$race_ethn == "3",]$log2_Serumcryptoxanthin, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_Serumcryptoxanthin, meta[meta$race_ethn == "4",]$log2_Serumcryptoxanthin, paired = F)
t.test(meta[meta$race_ethn == "3",]$log2_Serumcryptoxanthin, meta[meta$race_ethn == "4",]$log2_Serumcryptoxanthin, paired = F)

ggplot(meta, aes(x = log2_Serumcryptoxanthin, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.7, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 28),
        legend.text = element_text(size = 28),
        legend.position = "none") +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  labs(x = "Log2 Scaled Plasma Cryptoxanthin Concentration (mcg/dL)",
       y = "Density") +
  annotate(geom="text", size = 8, x=5.5, y=0.5, label="Welch's Two-Samples t-test
    1 vs 2 p-value = 0.0016
    2 vs 3 p-value = 0.0009
    2 vs 4 p-value = 0.0468")

#ggsave("./plots/meta_log2_Serumcryptoxanthin_density.png")

base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.position = c(0.8, 1.07),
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

p_log2_cryptoxanthin =
  ggplot(meta, aes(x = log2_Serumcryptoxanthin,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = expression(Log[2]~"Plasma"~beta*"-Cryptoxanthin Concentration (mcg/dL)"),
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=4, y=0.1, size = 2.5,
           label="Welch's Two-Samples t-test
  1 vs 2 p-value = 0.002
  2 vs 3 p-value = 0.001
  2 vs 4 p-value = 0.047")

ggsave("./plots/meta_log2_Serumcryptoxanthi_density_plasma.png", p_log2_cryptoxanthin,
       width = 85, height = 60, units = "mm", dpi = 600)

## lutein_zeaxanthin
ggplot(meta, aes(as.character(participant_id), lutein_zeaxanthin, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "Lutein Zeaxanthin")

ggsave("./plots/meta_lutein_zeaxanthin_bar.png")

# lutein_zeaxanthin difference between groups
t.test(meta[meta$race_ethn == "1",]$lutein_zeaxanthin, meta[meta$race_ethn == "2",]$lutein_zeaxanthin, paired = F)
t.test(meta[meta$race_ethn == "1",]$lutein_zeaxanthin, meta[meta$race_ethn == "3",]$lutein_zeaxanthin, paired = F)
t.test(meta[meta$race_ethn == "1",]$lutein_zeaxanthin, meta[meta$race_ethn == "4",]$lutein_zeaxanthin, paired = F)
t.test(meta[meta$race_ethn == "2",]$lutein_zeaxanthin, meta[meta$race_ethn == "3",]$lutein_zeaxanthin, paired = F)
t.test(meta[meta$race_ethn == "2",]$lutein_zeaxanthin, meta[meta$race_ethn == "4",]$lutein_zeaxanthin, paired = F)
t.test(meta[meta$race_ethn == "3",]$lutein_zeaxanthin, meta[meta$race_ethn == "4",]$lutein_zeaxanthin, paired = F)

ggplot(meta, aes(x = lutein_zeaxanthin, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = c(0.755, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "Lutein Zeaxanthin", y = "Density") +
  annotate(geom="text", size = 6, x=60, y=0.03, label="Welch's Two-Samples t-test
       1 vs 2 p-value = 0.02146")

ggsave("./plots/meta_lutein_zeaxanthin_density.png")

# log2_Serumlutein_zeaxanthin difference between groups
anova = aov(log2_Serumlutein_zeaxanthin ~ race_ethn, data = meta)
summary(anova)

t.test(meta[meta$race_ethn == "1",]$log2_Serumlutein_zeaxanthin, meta[meta$race_ethn == "2",]$log2_Serumlutein_zeaxanthin, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_Serumlutein_zeaxanthin, meta[meta$race_ethn == "3",]$log2_Serumlutein_zeaxanthin, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_Serumlutein_zeaxanthin, meta[meta$race_ethn == "4",]$log2_Serumlutein_zeaxanthin, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_Serumlutein_zeaxanthin, meta[meta$race_ethn == "3",]$log2_Serumlutein_zeaxanthin, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_Serumlutein_zeaxanthin, meta[meta$race_ethn == "4",]$log2_Serumlutein_zeaxanthin, paired = F)
t.test(meta[meta$race_ethn == "3",]$log2_Serumlutein_zeaxanthin, meta[meta$race_ethn == "4",]$log2_Serumlutein_zeaxanthin, paired = F)

ggplot(meta, aes(x = log2_Serumlutein_zeaxanthin, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.7, color = NA) +
  theme_classic() +
  theme(axis.text.x = element_text(size = 28),
        axis.text.y = element_text(size = 28),
        axis.title = element_text(size = 28),
        text = element_text(size = 28),
        legend.text = element_text(size = 28),
        legend.position = "none") +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  labs(x = "Log2 Scaled Plasma Lutein/Zeaxanthin Concentration (mcg/dL)",
       y = "Density") +
  annotate(geom="text", size = 8, x=5.65, y=0.8, label="Welch's Two-Samples t-test
    1 vs 2 p-value = 0.0373")

#ggsave("./plots/meta_log2_Serumlutein_zeaxanthin_density.png")

p_log2_lutein_zeaxanthin =
  ggplot(meta, aes(x = log2_Serumlutein_zeaxanthin,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = expression(Log[2]~"Plasma Lutein/Zeaxanthin Concentration (mcg/dL)"),
       y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=4.75, y=0.1, size = 2.5,
           label="Welch's Two-Samples t-test
  1 vs 2 p-value = 0.037")

ggsave("./plots/meta_log2_Serumlutein_zeaxanthin_density_plasma.png", p_log2_lutein_zeaxanthin,
       width = 85, height = 60, units = "mm", dpi = 600)

## Total_Cholesterol
ggplot(meta, aes(as.character(participant_id), Total_Cholesterol, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "Total Cholesterol")

ggsave("./plots/meta_Total_Cholesterol_bar.png")

# Total_Cholesterol difference between groups
t.test(meta[meta$race_ethn == "1",]$Total_Cholesterol, meta[meta$race_ethn == "2",]$Total_Cholesterol, paired = F)
t.test(meta[meta$race_ethn == "1",]$Total_Cholesterol, meta[meta$race_ethn == "3",]$Total_Cholesterol, paired = F)
t.test(meta[meta$race_ethn == "1",]$Total_Cholesterol, meta[meta$race_ethn == "4",]$Total_Cholesterol, paired = F)
t.test(meta[meta$race_ethn == "2",]$Total_Cholesterol, meta[meta$race_ethn == "3",]$Total_Cholesterol, paired = F)
t.test(meta[meta$race_ethn == "2",]$Total_Cholesterol, meta[meta$race_ethn == "4",]$Total_Cholesterol, paired = F)
t.test(meta[meta$race_ethn == "3",]$Total_Cholesterol, meta[meta$race_ethn == "4",]$Total_Cholesterol, paired = F)

ggplot(meta, aes(x = Total_Cholesterol, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = c(0.755, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "Total Cholesterol", y = "Density") +
  annotate(geom="text", size = 6, x=220, y=0.007, label="Welch's Two-Samples t-test
       1 vs 3 p-value = 0.0436")

ggsave("./plots/meta_Total_Cholesterol_density.png")

base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.position = "none", #c(0.8, 1.075)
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

p_choles <-
  ggplot(meta, aes(x = Total_Cholesterol,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = "Total Cholesterol", y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=150, y=0.0012, size = 2.5,
           label = "Welch's Two-Samples t-test\n1 vs 2 p-value = 0.0436")

ggsave("./plots/meta_Total_Cholesterol_skin.png", p_choles,
       width = 85, height = 60, units = "mm", dpi = 600)


## dc_mela_index
ggplot(meta, aes(as.character(participant_id), dc_mela_index, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "Melanin Index")

ggsave("./plots/meta_Melaninindex_bar.png")

# dc_mela_index difference between groups
t.test(meta[meta$race_ethn == "1",]$dc_mela_index, meta[meta$race_ethn == "2",]$dc_mela_index, paired = F)
t.test(meta[meta$race_ethn == "1",]$dc_mela_index, meta[meta$race_ethn == "3",]$dc_mela_index, paired = F)
t.test(meta[meta$race_ethn == "1",]$dc_mela_index, meta[meta$race_ethn == "4",]$dc_mela_index, paired = F)
t.test(meta[meta$race_ethn == "2",]$dc_mela_index, meta[meta$race_ethn == "3",]$dc_mela_index, paired = F)
t.test(meta[meta$race_ethn == "2",]$dc_mela_index, meta[meta$race_ethn == "4",]$dc_mela_index, paired = F)
t.test(meta[meta$race_ethn == "3",]$dc_mela_index, meta[meta$race_ethn == "4",]$dc_mela_index, paired = F)

ggplot(meta, aes(x = dc_mela_index, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = c(0.755, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "Melanin Index", y = "Density") +
  annotate(geom="text", size=8, x=1.5, y=1.6, label="Welch's Two-Samples t-test
           1 vs 3 p-value = 0.01283")

ggsave("./plots/meta_Melaninindex_density.png")

p_mela <-
  ggplot(meta, aes(x = dc_mela_index,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = "Melanin Index", y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=1.5, y=2.5, size = 2.5,
           label = "Welch's Two-Samples t-test\n1 vs 3 p-value = 0.0128")

ggsave("./plots/meta_dc_mela_index_skin.png", p_mela,
       width = 85, height = 60, units = "mm", dpi = 600)

## dc_hemo_index
ggplot(meta, aes(as.character(participant_id), dc_hemo_index, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "Hemoglobin Index")

ggsave("./plots/meta_Hemoglobinindex_bar.png")

# dc_hemo_index difference between groups
t.test(meta[meta$race_ethn == "1",]$dc_hemo_index, meta[meta$race_ethn == "2",]$dc_hemo_index, paired = F)
t.test(meta[meta$race_ethn == "1",]$dc_hemo_index, meta[meta$race_ethn == "3",]$dc_hemo_index, paired = F)
t.test(meta[meta$race_ethn == "1",]$dc_hemo_index, meta[meta$race_ethn == "4",]$dc_hemo_index, paired = F)
t.test(meta[meta$race_ethn == "2",]$dc_hemo_index, meta[meta$race_ethn == "3",]$dc_hemo_index, paired = F)
t.test(meta[meta$race_ethn == "2",]$dc_hemo_index, meta[meta$race_ethn == "4",]$dc_hemo_index, paired = F)
t.test(meta[meta$race_ethn == "3",]$dc_hemo_index, meta[meta$race_ethn == "4",]$dc_hemo_index, paired = F)

ggplot(meta, aes(x = dc_hemo_index, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = c(0.2, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "Hemoglobin Index", y = "Density") +
  annotate(geom="text", size = 6, x=1, y=0.7, label="Welch's Two-Samples t-test
  1 vs 2 p-value = 0.005216
           1 vs 3 p-value = 1.447e-09
           1 vs 4 p-value = 0.0001316
           2 vs 3 p-value = 0.002736")
  
ggsave("./plots/meta_Hemoglobinindex_density.png")

p_hemo <-
  ggplot(meta, aes(x = dc_hemo_index,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = "Hemoglobin Index", y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=1.3, y=0.9, size = 2.5, label = "Welch's Two-Samples t-test
  1 vs 2 p-value = 0.0052
  1 vs 3 p-value = 1.447e-09
  1 vs 4 p-value = 0.0001
  2 vs 3 p-value = 0.0027")

ggsave("./plots/meta_dc_hemo_index_skin.png", p_hemo,
       width = 85, height = 60, units = "mm", dpi = 600)

## foodcarotenoid
ggplot(meta, aes(as.character(participant_id), foodcarotenoid, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "Food Carotenoid")

ggsave("./plots/meta_foodcarotenoid_bar.png")

# foodcarotenoid difference between groups
t.test(meta[meta$race_ethn == "1",]$foodcarotenoid, meta[meta$race_ethn == "2",]$foodcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "1",]$foodcarotenoid, meta[meta$race_ethn == "3",]$foodcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "1",]$foodcarotenoid, meta[meta$race_ethn == "4",]$foodcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "2",]$foodcarotenoid, meta[meta$race_ethn == "3",]$foodcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "2",]$foodcarotenoid, meta[meta$race_ethn == "4",]$foodcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "3",]$foodcarotenoid, meta[meta$race_ethn == "4",]$foodcarotenoid, paired = F)

ggplot(meta, aes(x = foodcarotenoid, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = c(0.7, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "Food Carotenoid", y = "Density")

ggsave("./plots/meta_foodcarotenoid_density.png")

base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.position = c(0.7, 1),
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

p_food <-
  ggplot(meta, aes(x = foodcarotenoid,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = "Food Carotenoid", y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none")

ggsave("./plots/meta_foodcarotenoid_skin.png", p_food,
       width = 85, height = 60, units = "mm", dpi = 600)

## log2_foodcarotenoid
# foodcarotenoid difference between groups
t.test(meta[meta$race_ethn == "1",]$log2_foodcarotenoid, meta[meta$race_ethn == "2",]$log2_foodcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_foodcarotenoid, meta[meta$race_ethn == "3",]$log2_foodcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "1",]$log2_foodcarotenoid, meta[meta$race_ethn == "4",]$log2_foodcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_foodcarotenoid, meta[meta$race_ethn == "3",]$log2_foodcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "2",]$log2_foodcarotenoid, meta[meta$race_ethn == "4",]$log2_foodcarotenoid, paired = F)
t.test(meta[meta$race_ethn == "3",]$log2_foodcarotenoid, meta[meta$race_ethn == "4",]$log2_foodcarotenoid, paired = F)

base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7),
    plot.title = element_text(size = 9, hjust = 0.5),
    legend.position = c(0.25, 1),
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
p_food <-
  ggplot(meta, aes(x = log2_foodcarotenoid,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = expression(Log[2]~"Food Carotenoid Concentration"), y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none")

ggsave("./plots/meta_log2_foodcarotenoid_skin.png", p_food,
       width = 85, height = 60, units = "mm", dpi = 600)

## fruit
ggplot(meta, aes(as.character(participant_id), fruit, fill = factor(RaceEthnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "ID", y = "Fruit")

ggsave("./plots/meta_fruit_bar.png")

# fruit difference between groups
t.test(meta[meta$race_ethn == "1",]$fruit, meta[meta$race_ethn == "2",]$fruit, paired = F)
t.test(meta[meta$race_ethn == "1",]$fruit, meta[meta$race_ethn == "3",]$fruit, paired = F)
t.test(meta[meta$race_ethn == "1",]$fruit, meta[meta$race_ethn == "4",]$fruit, paired = F)
t.test(meta[meta$race_ethn == "2",]$fruit, meta[meta$race_ethn == "3",]$fruit, paired = F)
t.test(meta[meta$race_ethn == "2",]$fruit, meta[meta$race_ethn == "4",]$fruit, paired = F)
t.test(meta[meta$race_ethn == "3",]$fruit, meta[meta$race_ethn == "4",]$fruit, paired = F)

ggplot(meta, aes(x = fruit, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = c(0.755, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "Fruit", y = "Density") +
  annotate(geom="text", size = 6, x=17.5, y=0.15, label="Welch's Two-Samples t-test
       1 vs 2 p-value = 0.01343
       1 vs 3 p-value = 0.04027
       1 vs 4 p-value = 0.02746")

ggsave("./plots/meta_fruit_density.png")

p_fruit <-
  ggplot(meta, aes(x = fruit,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = "Fruit", y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none") +
  annotate(geom="text", x=15, y=0.1, size = 2.5, label = "Welch's Two-Samples t-test
  1 vs 2 p-value = 0.0134
  1 vs 3 p-value = 0.0403
  1 vs 4 p-value = 0.0275")

ggsave("./plots/meta_fruit_skin.png", p_fruit,
       width = 85, height = 60, units = "mm", dpi = 600)

## vege
ggplot(meta, aes(as.character(participant_id), vege, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "Vegetable")

ggsave("./plots/meta_vege_bar.png")

# vege difference between groups
t.test(meta[meta$race_ethn == "1",]$vege, meta[meta$race_ethn == "2",]$vege, paired = F)
t.test(meta[meta$race_ethn == "1",]$vege, meta[meta$race_ethn == "3",]$vege, paired = F)
t.test(meta[meta$race_ethn == "1",]$vege, meta[meta$race_ethn == "4",]$vege, paired = F)
t.test(meta[meta$race_ethn == "2",]$vege, meta[meta$race_ethn == "3",]$vege, paired = F)
t.test(meta[meta$race_ethn == "2",]$vege, meta[meta$race_ethn == "4",]$vege, paired = F)
t.test(meta[meta$race_ethn == "3",]$vege, meta[meta$race_ethn == "4",]$vege, paired = F)

ggplot(meta, aes(x = vege, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = c(0.755, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "Vegetable", y = "Density")

ggsave("./plots/meta_vege_density.png")

p_fruit <-
  ggplot(meta, aes(x = fruit,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = "Vegetable", y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none")

ggsave("./plots/meta_fruit_skin.png", p_fruit,
       width = 85, height = 60, units = "mm", dpi = 600)

## fv
ggplot(meta, aes(as.character(participant_id), fv, fill = factor(Race_Ethnicity))) +
  geom_bar(stat="identity", width = 0.5) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text.y = element_text(size = 20),
        axis.text.x = element_text(size = 6, angle = 90),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = "bottom") +
  scale_fill_viridis_d(name = "Race_Ethnicity") +
  labs(x = "ID", y = "FV")

ggsave("./plots/meta_fv_bar.png")

# fv difference between groups
t.test(meta[meta$race_ethn == "1",]$fv, meta[meta$race_ethn == "2",]$fv, paired = F)
t.test(meta[meta$race_ethn == "1",]$fv, meta[meta$race_ethn == "3",]$fv, paired = F)
t.test(meta[meta$race_ethn == "1",]$fv, meta[meta$race_ethn == "4",]$fv, paired = F)
t.test(meta[meta$race_ethn == "2",]$fv, meta[meta$race_ethn == "3",]$fv, paired = F)
t.test(meta[meta$race_ethn == "2",]$fv, meta[meta$race_ethn == "4",]$fv, paired = F)
t.test(meta[meta$race_ethn == "3",]$fv, meta[meta$race_ethn == "4",]$fv, paired = F)

ggplot(meta, aes(x = fv, group = race_ethn, fill = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.4, color = NA) +
  theme_classic() +
  theme(text = element_text(size = 20),
        axis.text = element_text(size = 20),
        plot.title = element_text(size = 28, hjust = 0.5),
        legend.position = c(0.755, 0.85)) +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups") +
  labs(x = "FV", y = "Density")

ggsave("./plots/meta_fv_density.png")

p_fv <-
  ggplot(meta, aes(x = fv,
                   color = factor(RaceEthnicity),
                   fill  = factor(RaceEthnicity))) +
  geom_density(adjust = 1, alpha = 0.35, linewidth = 0.6) +
  base_theme_nc +
  scale_fill_viridis_d(name = "Race & Ethnicity", option = "D") +
  scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(x = "Fruit & Vegatable", y = "Density") +
  coord_cartesian() +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_x_continuous(expand = expansion(add = c(0, 0))) +
  guides(fill = guide_legend(override.aes = list(color = NA, alpha = 0.8)),
         color = "none")

ggsave("./plots/meta_fv_skin.png", p_fruit,
       width = 85, height = 60, units = "mm", dpi = 600)
