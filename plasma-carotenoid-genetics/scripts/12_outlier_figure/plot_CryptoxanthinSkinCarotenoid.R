## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
setwd(CAROT_WORKDIR)
workdir = getwd()

# Load necessary libraries
library(ggplot2)
library(dplyr)
#library(patchwork)
library(ggpubr)

## Scatter plot for Serumcryptoxanthin and Skin Carotenoid
Aim1datafile_10_1_2021_v2.0 <- read.csv(file.path(CAROT_WORKDIR, "supporting_files/Aim1datafile_10_1_2021_v2.0.csv"), na.strings="NA")

# Create the scatter plot with trendline, labeled points, and correlation coefficient
skincarotenoid_serumcryptoxanthin <- 

ggplot(Aim1datafile_10_1_2021_v2.0, aes(x = log10(Serumcryptoxanthin_mcg.dL), y = skincarotenoid)) +
  geom_point(alpha = 0.8) +  # Scatter plot
  geom_point(data = subset(Aim1datafile_10_1_2021_v2.0, sample_name %in% c("PA2061")), 
             color = "#FDE725", fill = "#FDE725", size = 3) +  # Green point
  geom_point(data = subset(Aim1datafile_10_1_2021_v2.0, sample_name %in% c("PA1104", "PA2090")), 
             color = "#440154", fill = "#440154", size = 3) +  # Red points
  geom_smooth(method = "lm", se = FALSE) +  # Trendline without confidence interval
  geom_text(data = subset(Aim1datafile_10_1_2021_v2.0, sample_name %in% c("PA2061", "PA1104", "PA2090")),
            aes(label = case_when(
              sample_name == "PA2061" ~ "A",
              sample_name == "PA1104" ~ "B",
              sample_name == "PA2090" ~ "C")),
            vjust = -0.5, hjust = 0.5, size = 3) +  # Adjust label position and size
  labs(x = bquote(Log[10] ~ "Plasma Cryptoxanthin (mcg/dL)"), y = "Skin carotenoid") +  # Axes labels
  theme_classic() +
  theme(axis.text.x = element_text(size = 16),  # Adjust x-axis text size
        axis.text.y = element_text(size = 16),  # Adjust y-axis text size
        axis.title = element_text(size = 16)) + # Adjust axis title size
  stat_cor(label.x = 1.25, label.y = 2, size = 4.5)  # Add correlation coefficient

ggsave(file="./plots/skincarotenoid_serumcryptoxanthin.png", width=5, height=4.1, bg = "white", dpi = 350)


skincarotenoid_serumcryptoxanthin

ggplot(Aim1datafile_10_1_2021_v2.0, aes(x = log2(Serumcryptoxanthin_mcg.dL), y = skincarotenoid)) +
  geom_point(shape = 19, alpha = 0.6) +
  geom_point(data = subset(Aim1datafile_10_1_2021_v2.0, sample_name %in% c("PA2061")), 
             color = "#FDE725", fill = "#FDE725", shape = 19, size = 3) +
  geom_point(data = subset(Aim1datafile_10_1_2021_v2.0, sample_name %in% c("PA1104", "PA2090")), 
             color = "#440154", fill = "#440154", shape = 19, size = 3) +
  geom_smooth(method = "lm", se = T) +
  geom_text(data = subset(Aim1datafile_10_1_2021_v2.0, sample_name %in% c("PA2061", "PA1104", "PA2090")),
            aes(label = case_when(
              sample_name == "PA2061" ~ "A",
              sample_name == "PA1104" ~ "B",
              sample_name == "PA2090" ~ "C")),
            vjust = -0.3, hjust = 1.5, size = 4) +
  labs(x = bquote(Log[2] ~ "Plasma Cryptoxanthin (mcg/dL)"), y = "Skin carotenoid") +
  theme_classic() +
  theme(axis.text.x = element_text(size = 14),
        axis.text.y = element_text(size = 14),
        axis.title = element_text(size = 14)) +
  stat_cor(label.x = 4.75, label.y = 10, size = 4.5)

ggsave(file="./plots/skincarotenoid_serumcryptoxanthin.png", width=5, height=4.2, bg = "white", dpi = 350)


