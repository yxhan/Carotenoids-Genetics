## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# this is the script for plotting heritability analysis results
# updated 2026-03 for plasma and skin manuscripts rewriting 
setwd(CAROT_WORKDIR)
workdir = getwd()

list.files("./supporting_files", all.files = T)

library(ggplot2)
library(readxl)
library(dplyr)
library(viridis)     # for viridis palette (scale_fill_viridis_d)


# manuscript version
################################################################################
# heritability for cohort for each subspecies
heri_mds_all = read_excel("./supporting_files/HeritabilityAnalysis.xlsx", sheet = "heritability_mds_all")
heri_mds_all = na.omit(heri_mds_all)
names(heri_mds_all)

heri_mds_all_cohort = unique(heri_mds_all[, c("Carotenoid_label", "Whole_Cohort_Heritability")])

all_levels = c("Plasma Carotenoid",
               "Plasma alpha-Carotene",
               "Plasma beta-Carotene",
               "Plasma Cryptoxanthin",
               "Plasma Lycopene",
               "Plasma Lutein/Zeaxanthin",
               "Skin Carotenoid")

# common labels mapping (re-usable)
x_labels <- c(
  "Plasma Carotenoid" = " Carotenoid",
  "Plasma alpha-Carotene" = expression(" " * alpha * "-Carotene"),
  "Plasma beta-Carotene" = expression(" " * beta * "-Carotene"),
  "Plasma Cryptoxanthin" = expression(" " * beta * "-Cryptoxanthin"),
  "Plasma Lycopene" = " Lycopene",
  "Plasma Lutein/Zeaxanthin" = " Lutein/Zeaxanthin",
  "Skin Carotenoid" = "Skin Carotenoid"
)

# plasma manuscript
plasma_levels = all_levels[1:6]
heri_mds_all_cohort_plasma = heri_mds_all_cohort %>%
  filter(Carotenoid_label %in% plasma_levels) %>%
  mutate(Carotenoid_label = factor(Carotenoid_label, levels = plasma_levels))

plot_plasma =
ggplot(heri_mds_all_cohort_plasma, 
       aes(x = Carotenoid_label, y = Whole_Cohort_Heritability, fill = Carotenoid_label)) +
  geom_bar(stat = "identity", position = "dodge",  alpha = 1, width = 0.75) +
  #geom_errorbar(aes(ymin = Heritability - SE, ymax = Heritability + SE), position = position_dodge(width = 0.9), width = 0.25) +
  geom_text(aes(label = round(Whole_Cohort_Heritability, 2)), vjust = -0.5, size = 3) +
  labs(x = NULL,y = "Estimated Heritability") +
  theme_classic() +
  theme(text = element_text(family = "Helvetica", size = 8),
        axis.title = element_text(size = 9),
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8, angle = 30, hjust = 1), # small angle, readable
        legend.position = "none",
        plot.margin = margin(t = 5, r = 5, b = 5, l = 5, unit = "pt")) +
  coord_cartesian(ylim = c(0.0, 0.5)) +
  scale_x_discrete(expand = expansion(mult = c(0.2, 0.2))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_grey(start = 0.3, end = 0.7) +
  scale_x_discrete(labels = c("Plasma Carotenoid" = "Total\nCarotenoids",
                              "Plasma alpha-Carotene" = expression(alpha * "-Carotene"),
                              "Plasma beta-Carotene" = expression(beta * "-Carotene"),
                              "Plasma Cryptoxanthin" = expression(beta * "-Cryptoxanthin"),
                              "Plasma Lycopene" = "Lycopene",
                              "Plasma Lutein/Zeaxanthin" = "Lutein/\nZeaxanthin"))

ggsave("./plots/v4/heritability_species_mds_4manuscript_grey_plasma.png", plot_plasma,
       width = 85, height = 70, units = "mm", dpi = 300)


# skin manuscript
skin_levels <- c(all_levels[1], all_levels[7])  # "Plasma Carotenoid" and "Skin Carotenoid"
heri_mds_all_cohort_skin <- heri_mds_all_cohort %>%
  filter(Carotenoid_label %in% skin_levels) %>%
  mutate(Carotenoid_label = factor(Carotenoid_label, levels = skin_levels))

plot_skin =
ggplot(heri_mds_all_cohort_skin,
       aes(x = Carotenoid_label, y = Whole_Cohort_Heritability, fill = Carotenoid_label)) +
  geom_bar(stat = "identity", position = "dodge", alpha = 1, width = 0.4) +
  geom_text(aes(label = round(Whole_Cohort_Heritability, 2)), vjust = -0.5, size = 3) +
  labs(x = NULL, y = "Estimated Heritability") +
  theme_classic() +
  theme(text = element_text(family = "Helvetica", size = 8),
        axis.title = element_text(size = 9),
        axis.text.y = element_text(size = 8),
        axis.text.x = element_text(size = 8, angle = 0, hjust = 0.5),
        legend.position = "none",
        plot.margin = margin(t = 5, r = 5, b = 5, l = 5, unit = "pt")) +
  coord_cartesian(ylim = c(0.0, 0.5)) +
  scale_x_discrete(expand = expansion(mult = c(0.2, 0.2))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_grey(start = 0.7, end = 0.3) +
  scale_x_discrete(labels = c("Plasma Carotenoid" = "Total Plasma Carotenoids",
                              "Skin Carotenoid"   = "Skin Carotenoid"))
    
ggsave("./plots_skin/heritability_species_mds_4manuscript_grey_skin.png", plot_skin,
       width = 85, height = 60, units = "mm", dpi = 300)
    
########################### heritability for cohort for each subspecies and each group
heri_mds_all_Asian = read_excel("./supporting_files/HeritabilityAnalysis.xlsx", sheet = "heritability_mds_all+Asian")
heri_mds_all_Asian = na.omit(heri_mds_all_Asian)
names(heri_mds_all_Asian)

heri_mds_all_Asian$Race_Ethnicity = factor(heri_mds_all_Asian$Race_Ethnicity, 
                                           levels = c("East Asian", "South Asian", "Hispanic", 
                                                      "Non-Hispanic Black", "Non-Hispanic White"))

heri_mds_all_Asian$Carotenoid_label_2 = factor(heri_mds_all_Asian$Carotenoid_label, 
                                              levels = c("Plasma Carotenoid", 
                                                         "Plasma alpha-Carotene", 
                                                         "Plasma beta-Carotene", 
                                                         "Plasma Cryptoxanthin", 
                                                         "Plasma Lycopene",
                                                         "Plasma Lutein/Zeaxanthin",
                                                         "Skin Carotenoid"))
plasma_levels <- c("Plasma Carotenoid",
                   "Plasma alpha-Carotene",
                   "Plasma beta-Carotene",
                   "Plasma Cryptoxanthin",
                   "Plasma Lycopene",
                   "Plasma Lutein/Zeaxanthin")

# facet labels with Greek letters (parsed expressions)
labels_map = c(
  "Plasma Carotenoid"        = '"Total Plasma\nCarotenoids"',
  "Plasma alpha-Carotene"    = 'alpha * "-Carotene"',
  "Plasma beta-Carotene"     = 'beta * "-Carotene"',
  "Plasma Cryptoxanthin"     = 'beta * "-Cryptoxanthin"',
  "Plasma Lycopene"          = '"Lycopene"',
  "Plasma Lutein/Zeaxanthin" = '"Lutein/\nZeaxanthin"'
)

heri_mds_all_Asian_plasma = heri_mds_all_Asian %>%
  filter(Carotenoid_label_2 %in% plasma_levels) %>%
  mutate(Carotenoid_label_2 = factor(Carotenoid_label_2, 
                                     levels = plasma_levels,
                                     labels = labels_map[plasma_levels]))

base_theme = theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 9),
    axis.title = element_text(size = 9),
    axis.text.y = element_text(size = 8),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 8),
    strip.background = element_blank(),
    strip.placement = "outside",
    legend.position = c(0.85, 0.25), #"right",
    legend.text = element_text(size = 8),
    legend.title = element_text(size = 9),
    plot.margin = margin(t = 5, r = 6, b = 5, l = 6, unit = "pt")
  )

plot_asian_plasma =
ggplot(heri_mds_all_Asian_plasma, 
       aes(x = Race_Ethnicity, y = Heritability, fill = Race_Ethnicity)) +
  geom_col(width = 1, alpha = 1) + 
  facet_wrap(~ Carotenoid_label_2,
             nrow = 2,
             strip.position = "bottom",
             labeller = label_parsed) + 
  labs(x = NULL, y = "Estimated heritability") +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  coord_cartesian(ylim = c(0, y_max)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  scale_x_discrete(expand = expansion(mult = c(0, 0))) + 
  base_theme

ggsave("./plots/v4/heritability_species_mds_Asian_plasma_side.png", plot_asian_plasma, 
       width = 180, height = 100, units = "mm", dpi = 600)

# relative heritability
plot_asian_plasma_relative =
  ggplot(heri_mds_all_Asian_plasma, 
         aes(x = Race_Ethnicity, y = Ratio, fill = Race_Ethnicity)) +
  geom_col(width = 1, alpha = 1) + 
  facet_wrap(~ Carotenoid_label_2,
             nrow = 2,
             strip.position = "bottom",
             labeller = label_parsed) + 
  labs(x = NULL, y = "Relative heritability") +
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  #coord_cartesian(ylim = c(0, y_max)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  scale_x_discrete(expand = expansion(mult = c(0, 0))) + 
  base_theme

ggsave("./plots/v4/heritability_species_mds_Asian_plasma_relative.png", plot_asian_plasma_relative, 
       width = 180, height = 100, units = "mm", dpi = 600)

# skin heritability
skin_levels <- c("Plasma Carotenoid", "Skin Carotenoid")

skin_labels_map = c("Plasma Carotenoid" = '"Total Plasma\nCarotenoids"', 
                    "Skin Carotenoid"   = '"Skin Carotenoid"')

heri_mds_all_Asian_skin = heri_mds_all_Asian %>%
  filter(Carotenoid_label_2 %in% skin_levels) %>%
  mutate(Carotenoid_label_2 = factor(Carotenoid_label_2, 
                                     levels = skin_levels,
                                     labels = skin_labels_map[skin_levels]))
base_theme = theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 9),
    axis.title = element_text(size = 9),
    axis.text.y = element_text(size = 8),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    strip.text = element_text(size = 8),
    strip.background = element_blank(),
    strip.placement = "outside",
    legend.position = c(0.805, 0.7), #"right",
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 8),
    plot.margin = margin(t = 5, r = 6, b = 5, l = 6, unit = "pt")
  )

plot_asian_skin =
  ggplot(heri_mds_all_Asian_skin, 
         aes(x = Race_Ethnicity, y = Heritability, fill = Race_Ethnicity)) +
  geom_col(width = 0.5, alpha = 1) + 
  labs(x = NULL, y = "Estimated heritability") +
  facet_wrap(~ Carotenoid_label_2,
             nrow = 1,
             strip.position = "bottom",
             labeller = label_parsed) + 
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  coord_cartesian(ylim = c(0, y_max)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  scale_x_discrete(expand = expansion(mult = c(0.1, 0.1))) + 
  base_theme

ggsave("./plots/v4/heritability_species_mds_Asian_skin.png", plot_asian_skin, 
       width = 180, height = 100, units = "mm", dpi = 600)

# skin relative heritability
plot_asian_skin_relative =  
  ggplot(heri_mds_all_Asian_skin, 
         aes(x = Race_Ethnicity, y = Ratio, fill = Race_Ethnicity)) +
  geom_col(width = 0.5, alpha = 1) + 
  labs(x = NULL, y = "Relative heritability") +
  facet_wrap(~ Carotenoid_label_2,
             nrow = 1,
             strip.position = "bottom",
             labeller = label_parsed) + 
  scale_fill_viridis_d(name = "Race & Ethnicity") +
  #coord_cartesian(ylim = c(0, y_max)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.02))) +
  scale_x_discrete(expand = expansion(mult = c(0.05, 0.05))) + 
  base_theme

ggsave("./plots/v4/heritability_species_mds_Asian_skin_relative.png", plot_asian_skin_relative, 
       width = 180, height = 100, units = "mm", dpi = 600)














################################################################################
# plasma carotenoid
heri_mds = read_excel("./supporting_files/HeritabilityAnalysis.xlsx", sheet = "heritability_mds")
heri_mds = na.omit(heri_mds)
names(heri_mds)

ggplot(heri_mds, aes(x = Carotenoid_label, y = Heritability, fill = Race_Ethnicity)) +
  geom_bar(stat = "identity", position = "dodge",  alpha = .75, width = 1) +
  #geom_errorbar(aes(ymin = Heritability - SE, ymax = Heritability + SE), position = position_dodge(width = 0.9), width = 0.25) +
  facet_wrap(~ Carotenoid_label, scales = "free_x", nrow = 2, 
             strip.position = "bottom") +
  labs(x = "Carotenoid in Race-Ethnicity Groups", y = "Estimate Heritability") +
  theme_classic() +
  theme(text = element_text(size = 28),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 28),
        legend.position = c(0.2, 0.35),
        legend.text=element_text(size = 28),
        strip.background = element_blank(),
        strip.placement = "outside") +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups")
  #scale_fill_manual(values = c("AfricanAmerican" = "purple4", "Asian" = "darkturquoise", "Non-Hispanic White" = "red3", "Hispanic" = "orange"))

ggsave("./plots/v4/heritability_ancestry_mds_4manuscript.png")

# relative heritability
ggplot(heri_mds, aes(x = Carotenoid_label, y = Ratio, fill = Race_Ethnicity)) +
  geom_bar(stat = "identity", position = "dodge",  alpha = 1, width = 1) +
  #geom_errorbar(aes(ymin = Heritability - SE, ymax = Heritability + SE), position = position_dodge(width = 0.9), width = 0.25) +
  facet_wrap(~ Carotenoid_label, scales = "free_x", nrow = 2, 
             strip.position = "bottom") +
  labs(x = "Carotenoid in Race-Ethnicity Groups", y = "Relative Heritability") +
  theme_classic() +
  theme(text = element_text(size = 28),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 28),
        legend.position = c(0.2, 0.35),
        legend.text=element_text(size = 28),
        strip.background = element_blank(),
        strip.placement = "outside") +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups")
#scale_fill_manual(values = c("AfricanAmerican" = "purple4", "Asian" = "darkturquoise", "Non-Hispanic White" = "red3", "Hispanic" = "orange"))

ggsave("./plots/v4/heritability_ancestry_mds_4manuscript_relativeHeritability.png")




# skin carotenoid
heri_mds.skin = read_excel("./supporting_files/HeritabilityAnalysis.xlsx", sheet = "heritability_mds_skin")
heri_mds.skin = na.omit(heri_mds.skin)

ggplot(heri_mds.skin, aes(x = Carotenoid_label, y = Heritability, fill = Race_Ethnicity)) +
  geom_bar(stat = "identity", position = "dodge",  alpha = 1, width = 0.75) +
  #geom_errorbar(aes(ymin = Heritability - SE, ymax = Heritability + SE), position = position_dodge(width = 0.9), width = 0.25) +
  facet_wrap(~ Carotenoid_label, scales = "free_x", nrow = 1, strip.position = "bottom") +
  labs(x = "Carotenoid in Race-Ethnicity Groups", y = "Heritability") +
  theme_classic() +
  theme(text = element_text(size = 36),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 36),
        legend.position = c(0.25, 0.88),
        legend.text=element_text(size = 28),
        strip.background = element_blank(),
        strip.placement = "outside") +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups")
#scale_fill_manual(values = c("AfricanAmerican" = "purple4", "Asian" = "darkturquoise", "Non-Hispanic White" = "red3", "Hispanic" = "orange"))

ggsave("./plots/v4/heritability_ancestry_mds_4manuscript_skin.png")


# skin carotenoid relative heritability
heri_mds.skin = read_excel("./supporting_files/HeritabilityAnalysis.xlsx", sheet = "heritability_mds_skin")
heri_mds.skin = na.omit(heri_mds.skin)

ggplot(heri_mds.skin, aes(x = Carotenoid_label, y = Ratio, fill = Race_Ethnicity)) +
  geom_bar(stat = "identity", position = "dodge",  alpha = 1, width = 0.75) +
  #geom_errorbar(aes(ymin = Heritability - SE, ymax = Heritability + SE), position = position_dodge(width = 0.9), width = 0.25) +
  facet_wrap(~ Carotenoid_label, scales = "free_x", nrow = 1, strip.position = "bottom") +
  labs(x = "Carotenoid in Race-Ethnicity Groups", y = "Relative Heritability") +
  theme_classic() +
  theme(text = element_text(size = 30),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 30),
        legend.position = c(0.25, 0.88),
        legend.text=element_text(size = 28),
        strip.background = element_blank(),
        strip.placement = "outside") +
  scale_fill_viridis_d(name = "Race & Ethnicity Groups")
#scale_fill_manual(values = c("AfricanAmerican" = "purple4", "Asian" = "darkturquoise", "Non-Hispanic White" = "red3", "Hispanic" = "orange"))

ggsave("./plots/v4/heritability_ancestry_mds_4manuscript_skin_relativeHeritability.png")

################################################################################




# ASHG poster version
heri_mds = read_excel("./supporting_files/HeritabilityAnalysis.xlsx", sheet = "heritability_mds_original")
heri_mds = na.omit(heri_mds)
names(heri_mds)

ggplot(heri_mds, aes(x = Carotenoid, y = Heritability, fill = Race_Ethnicity)) +
  geom_bar(stat = "identity", position = "dodge",  alpha = 0.8, width = .5) +
  #geom_errorbar(aes(ymin = Heritability - SE, ymax = Heritability + SE), position = position_dodge(width = 0.9), width = 0.25) +
  facet_wrap(~ Carotenoid, scales = "free_x", nrow = 2) +
  labs(x = "Carotenoid in Race-Ethnicity Groups", y = "Heritability") +
  theme_classic() +
  theme(text = element_text(size = 30),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 30),
        legend.position = c(0.625, 0.35),
        legend.text=element_text(size = 30)) +
  scale_fill_viridis_d(name = "Race_Ethnicity")
  #scale_fill_manual(values = c("1-AfricanAmerican" = "purple4", "2-Asian" = "darkturquoise", "3-Non-Hispanic White" = "red3", "4-Hispanic" = "orange"))

ggsave("./plots/v4/heritability_ancestry_mds.png")
ggsave("./plots/v4/heritability_ancestry_mds_error.png")

#
heri_self = read_excel("./supporting_files/VeggieMeterAim2_Data-10.10.2022.xlsx", sheet = "heritability_self")
heri_self = na.omit(heri_self)
names(heri_self)

ggplot(heri_self, aes(x = Carotenoid, y = Heritability, fill = Race_Ethnicity)) +
  geom_bar(stat = "identity", position = "dodge") +
  #geom_errorbar(aes(ymin = Heritability - SE, ymax = Heritability + SE), position = position_dodge(width = 0.9), width = 0.25) +
  facet_wrap(~ Carotenoid, scales = "free_x", nrow = 2) +
  labs(x = "Carotenoid in Race-Ethnicity Groups", y = "Heritability") +
  theme_classic() +
  theme(text = element_text(size = 14),
        axis.text.x = element_blank(),
        plot.title = element_text(size = 14, hjust = 0),
        legend.position = c(0.9,0.2))

ggsave("./plots/v4/heritability_ancestry_self.png")
ggsave("./plots/v4/heritability_ancestry_self_error.png")
