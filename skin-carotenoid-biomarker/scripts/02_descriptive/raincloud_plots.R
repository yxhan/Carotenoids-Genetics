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

meta$RaceEthnicity = c("Non-Hispanic Black")
meta[meta$race_ethn == 2,]$RaceEthnicity = c("Asian")
meta[meta$race_ethn == 3,]$RaceEthnicity = c("Non-Hispanic White")
meta[meta$race_ethn == 4,]$RaceEthnicity = c("Hispanic")

table(meta$RaceEthnicity)
meta$RaceEthnicity = factor(meta$RaceEthnicity)

# log2 transformation
meta$uptakecarotenoid =  meta$serumcarotenoid - meta$skincarotenoid
meta$log2_uptakecarotenoid = log2(meta$log2_uptakecarotenoid)
meta$log2_serumcarotenoid = log2(meta$serumcarotenoid)
meta$log2_skincarotenoid = log2(meta$skincarotenoid)
meta$log2_serumcarotenoid = log2(meta$serumcarotenoid_mcg.dL)
meta$log2_Serumalpha_Carotene = log2(meta$Serumalpha_Carotene_mcg.dL)
meta$log2_SerumTotal_beta_Carotene = log2(meta$SerumTotal_beta_Carotene_mcg.dL)
meta$log2_SerumTotal_Lycopene = log2(meta$SerumTotal_Lycopene_mcg.dL)

library(dplyr)
library(ggdist)
library(ggplot2)

# NOTE: extracted from legacy plotMetadata.R (header + horizontal raincloud block).
# dplyr/ggdist were previously attached earlier in an interactive session.
dir.create("plots_skin", showWarnings = FALSE)


############################################################
## Raincloud plots: hemoglobin and melanin indices by group -- horizontal
############################################################

base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7, color = "black"),
    legend.position = "none",
    plot.margin = margin(4, 6, 4, 6, unit = "pt"),
    panel.border = element_blank()
  )

############################################################
## Helper function
############################################################
fmt_p <- function(p) {
  ifelse(p < 0.001, formatC(p, format = "e", digits = 2), sprintf("%.3f", p))
}

make_density <- function(x) {
  x <- x[is.finite(x)]
  if (length(unique(x)) < 2) {
    return(data.frame(value = numeric(0), density = numeric(0)))
  }
  d <- density(x, n = 256, na.rm = TRUE)
  data.frame(value = d$x, density = d$y)
}

raincloud_one <- function(data, feature, xlab, outfile) {
  
  group_gap <- 1.25
  
  df <- data %>%
    select(RaceEthnicity, all_of(feature)) %>%
    rename(value = all_of(feature)) %>%
    filter(!is.na(value), !is.na(RaceEthnicity)) %>%
    mutate(y0 = as.numeric(RaceEthnicity) * group_gap)
  
  p_welch <- oneway.test(value ~ RaceEthnicity, data = df)$p.value
  overall_mean <- mean(df$value, na.rm = TRUE)
  
  dens_df <- df %>%
    group_by(RaceEthnicity, y0) %>%
    group_modify(~ make_density(.x$value)) %>%
    ungroup() %>%
    group_by(RaceEthnicity) %>%
    mutate(
      density_scaled = density / max(density, na.rm = TRUE) * 0.5,
      y_base = y0 + 0.20,
      y_top = y_base + density_scaled
    ) %>%
    ungroup()
  
  box_df <- df %>%
    group_by(RaceEthnicity, y0) %>%
    summarise(
      q1 = quantile(value, 0.25, na.rm = TRUE),
      med = median(value, na.rm = TRUE),
      q3 = quantile(value, 0.75, na.rm = TRUE),
      iqr = IQR(value, na.rm = TRUE),
      xmin = max(min(value, na.rm = TRUE), q1 - 1.5 * iqr),
      xmax = min(max(value, na.rm = TRUE), q3 + 1.5 * iqr),
      .groups = "drop"
    ) %>%
    mutate(
      y_box = y0 - 0.3,
      y_box_min = y_box - 0.10,
      y_box_max = y_box + 0.10
    )
  
  set.seed(123)
  
  p <- ggplot() +
    
    ## overall cohort mean
    geom_vline(
      xintercept = overall_mean,
      linetype = "dashed",
      linewidth = 0.5,
      color = "grey60"
    ) +
    
    ## density on top
    geom_ribbon(
      data = dens_df,
      aes(
        x = value,
        ymin = y_base,
        ymax = y_top,
        fill = RaceEthnicity,
        color = RaceEthnicity,
        group = RaceEthnicity
      ),
      alpha = 0.75,
      linewidth = 0.25
    ) +
    
    ## points in the middle
    geom_point(
      data = df,
      aes(x = value, y = y0, color = RaceEthnicity),
      position = position_jitter(width = 0, height = 0.05),
      size = 0.85,
      alpha = 0.80,
      stroke = 0
    ) +
    
    ## boxplot whisker
    geom_segment(
      data = box_df,
      aes(x = xmin, xend = xmax, y = y_box, yend = y_box),
      linewidth = 0.35,
      color = "black"
    ) +
    
    ## box
    geom_rect(
      data = box_df,
      aes(
        xmin = q1,
        xmax = q3,
        ymin = y_box_min,
        ymax = y_box_max,
        fill = RaceEthnicity
      ),
      color = "black",
      alpha = 0.90,
      linewidth = 0.30
    ) +
    
    ## median
    geom_segment(
      data = box_df,
      aes(x = med, xend = med, y = y_box_min, yend = y_box_max),
      linewidth = 0.65,
      color = "black"
    ) +
    
    ## P value inside plot
    annotate(
      "text",
      x = Inf,
      y = max(df$y0) + 0.95,
      label = paste0("Welch ANOVA P = ", fmt_p(p_welch)),
      hjust = 1.9, #2.05
      vjust = 1.25,
      size = 2.4,
      family = "Helvetica"
    ) +
    
    scale_fill_viridis_d(option = "D") +
    scale_color_viridis_d(option = "D") +
    scale_y_continuous(
      breaks = seq_along(levels(df$RaceEthnicity)) * group_gap,
      labels = levels(df$RaceEthnicity),
      limits = c(group_gap - 0.55,
                 length(levels(df$RaceEthnicity)) * group_gap + 0.95),
      expand = c(0, 0)
    ) +
    coord_cartesian(clip = "off") +
    base_theme_nc +
    labs(x = xlab, y = NULL)
  
  ggsave(
    paste0("./plots_skin/", outfile, ".png"),
    p,
    width = 85,
    height = 60,
    units = "mm",
    dpi = 600
  )
  
  ggsave(
    paste0("./plots_skin/", outfile, ".pdf"),
    p,
    width = 85,
    height = 60,
    units = "mm"
  )
  
  return(p)
}

p_hemo <- raincloud_one(
  meta,
  feature = "dc_hemo_index",
  xlab = "Hemoglobin Index",
  outfile = "raincloud_hemoglobin_index_horizontal"
)

p_mela <- raincloud_one(
  meta,
  feature = "dc_mela_index",
  xlab = "Melanin Index",
  outfile = "raincloud_melanin_index_horizontal"
)

p_skin <- raincloud_one(
  meta,
  feature = "skincarotenoid",
  xlab = "Skin Carotenoid Score",
  outfile = "raincloud_skin_carotenoid_horizontal"
)

p_plasma <- raincloud_one(
  meta,
  feature = "log2_serumcarotenoid",
  xlab = expression(Log[2]~"Plasma Total Carotenoids"),
  outfile = "raincloud_log2_plasma_total_horizontal"
)

