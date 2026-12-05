## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# Combine existing Study and Intervention baseline results for Figure 2A-B.

setwd(CAROT_WORKDIR)
workdir = getwd()

library(ggplot2)
library(patchwork)

study_plot = readRDS("./plots_skin/combined_cohorts_host_factors/Study_cohort_host_factors.rds")
intervention_plot = readRDS("./plots_skin/combined_cohorts_host_factors/Intervention_cohort_host_factors.rds")

host_order = c("BMI", "Total cholesterol", "Hemoglobin index", "Melanin index")
block_order = c("Adiposity", "Lipid transport", "Optics")

# Check summaries rather than silently dropping unmatched terms.
check_export <- function(z, cohort_name) {
  needed <- c("effects", "iqr", "blocks", "n")
  if (!all(needed %in% names(z))) {
    stop(cohort_name, ": export does not contain the required components.")
  }
  stopifnot(
    nrow(z$effects) == 4L,
    !anyDuplicated(as.character(z$effects$term)),
    setequal(as.character(z$effects$term), host_order),
    all(c("est", "lcl", "ucl") %in% names(z$effects)),
    all(is.finite(as.matrix(z$effects[c("est", "lcl", "ucl")]))),
    all(z$effects$lcl <= z$effects$est),
    all(z$effects$est <= z$effects$ucl),
    all(host_order %in% names(z$iqr)),
    all(is.finite(z$iqr[host_order])),
    all(z$iqr[host_order] > 0),
    nrow(z$blocks) == 3L,
    !anyDuplicated(as.character(z$blocks$block)),
    setequal(as.character(z$blocks$block), block_order),
    all(is.finite(z$blocks$pr2)),
    all(z$blocks$pr2 >= 0 & z$blocks$pr2 <= 1),
    length(z$n) == 1L, is.finite(z$n), z$n > 0
  )
  invisible(TRUE)
}
check_export(study_plot, "Study Cohort")
check_export(intervention_plot, "Intervention Cohort")

# The original figures use each cohort's own IQR. Convert the Intervention
# effects and CI endpoints to Study Cohort IQR increments, without refitting:
# (beta * IQR_intervention) * (IQR_study / IQR_intervention) = beta * IQR_study.
intervention_effects <- intervention_plot$effects
term_names <- as.character(intervention_effects$term)
scale_ratio <- unname(study_plot$iqr[term_names] / intervention_plot$iqr[term_names])

for (nm in c("est", "lcl", "ucl")) {
  intervention_effects[[nm]] <- intervention_effects[[nm]] * scale_ratio
}

# Retain the original cohort-specific analyses. Combine plotting rows only.
fig2_effects <- rbind(
  transform(study_plot$effects, cohort = "Study"),
  transform(intervention_effects, cohort = "Intervention")
)
fig2_blocks <- rbind(
  transform(study_plot$blocks, cohort = "Study"),
  transform(intervention_plot$blocks, cohort = "Intervention")
)

cohort_levels <- c("Study", "Intervention")
cohort_colors <- c(Study = "#0072B2", Intervention = "#D55E00")
cohort_shapes <- c(Study = 16, Intervention = 15)
# cohort_labels <- c(
#   Study = sprintf("Study Cohort (N = %d)", study_plot$n),
#   Intervention = sprintf("Intervention baseline (N = %d)", intervention_plot$n)
# )
cohort_labels <- c(
  Study = sprintf("Study Cohort"),
  Intervention = sprintf("Intervention baseline"))
fig2_effects$cohort <- factor(fig2_effects$cohort, levels = cohort_levels)
fig2_blocks$cohort <- factor(fig2_blocks$cohort, levels = cohort_levels)

# Explicit row offsets keep Study above Intervention in both panels.
fig2_effects$y <- match(as.character(fig2_effects$term), rev(host_order)) +
  ifelse(fig2_effects$cohort == "Study", 0.15, -0.15)
fig2_blocks$y <- match(as.character(fig2_blocks$block), rev(block_order)) +
  ifelse(fig2_blocks$cohort == "Study", 0.15, -0.15)
fig2_blocks$label <- ifelse(
  fig2_blocks$pr2 < 0.001, "<0.001", sprintf("%.3f", fig2_blocks$pr2)
)

base_theme_nc <- theme_classic() +
  theme(text = element_text(family = "Helvetica", size = 8),
        axis.title = element_text(size = 8),
        axis.text = element_text(size = 7, color = "black"),
        plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
        legend.position = "inside",
        legend.position.inside = c(0.75, 0.9),
        #legend.justification.inside = c(0, 0.5),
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


# At least +/-50, expanding when necessary so no CI is truncated.
forest_bound <- max(
  50, 10 * ceiling(max(abs(c(fig2_effects$lcl, fig2_effects$ucl))) / 10)
)
p2A <- ggplot(fig2_effects, aes(x = est, y = y, color = cohort)) +
  geom_vline(xintercept = 0, linetype = 2, color = "grey55", linewidth = 0.5) +
  geom_errorbar(
    aes(xmin = lcl, xmax = ucl), orientation = "y",
    width = 0.12, linewidth = 0.55, show.legend = FALSE
  ) +
  geom_point(aes(shape = cohort), size = 2.2) +
  scale_color_manual(
    values = cohort_colors, breaks = cohort_levels,
    labels = cohort_labels, name = "Cohort"
  ) +
  scale_shape_manual(
    values = cohort_shapes, breaks = cohort_levels,
    labels = cohort_labels, name = "Cohort"
  ) +
  scale_y_continuous(
    breaks = seq_along(host_order), labels = rev(host_order),
    limits = c(0.5, 5.5), expand = expansion(mult = 0) # Room for the inside legend
  ) +
  coord_cartesian(xlim = c(-forest_bound, forest_bound)) +
  labs(
    x = "Adjusted difference in mismatch per IQR increase",
    y = NULL
  ) +
  base_theme_nc

block_labels <- c(
  Adiposity = "Adiposity:\nBMI",
  "Lipid transport" = "Lipid transport proxy:\ntotal cholesterol",
  Optics = "Skin/readout indices:\nhemoglobin + melanin"
)
block_upper <- max(0.105, 1.30 * max(fig2_blocks$pr2))
p2B <- ggplot(fig2_blocks, aes(x = pr2, y = y, fill = cohort)) +
  geom_col(orientation = "y", width = 0.24) +
  geom_text(
    aes(label = label), hjust = -0.12, size = 2.3,
    family = "Helvetica", color = "black", show.legend = FALSE
  ) +
  scale_fill_manual(
    values = cohort_colors, breaks = cohort_levels,
    labels = cohort_labels, name = "Cohort"
  ) +
  scale_y_continuous(
    breaks = seq_along(block_order),
    labels = unname(block_labels[rev(block_order)]),
    limits = c(0.35, 3.5), expand = expansion(mult = 0) 
  ) +
  scale_x_continuous(
    limits = c(0, block_upper),
    breaks = pretty(c(0, block_upper), n = 4),
    expand = expansion(mult = 0)
  ) +
  labs(x = expression("Block partial " * R^2), y = NULL) +
  base_theme_nc

# Display and save the plots separately. No panel tags or combined layout.
print(p2A)
print(p2B)

ggsave(
  file.path("./plots_skin/combined_cohorts_host_factors", "combined_cohorts_host_factors_forest.png"), 
  plot = p2A,
  width = 85, height = 60, units = "mm", dpi = 600
)
ggsave(
  file.path("./plots_skin/combined_cohorts_host_factors", "combined_cohorts_host_factors_blocks.png"),  
  plot = p2B,
  width = 85, height = 60, units = "mm", dpi = 600
)

fig2_dir <- "./plots_skin/combined_cohorts_host_factors"  # FIX: variable was undefined
saveRDS(
  list(pA = p2A, pB = p2B, effects = fig2_effects,
       blocks = fig2_blocks, study_iqr = study_plot$iqr),
  file.path(fig2_dir, "combined_cohort_comparison_plots.rds")
)
write.csv(fig2_effects, file.path("./plots_skin/combined_cohorts_host_factors", "forest_combined_values.csv"), row.names = FALSE)
write.csv(fig2_blocks, file.path("./plots_skin/combined_cohorts_host_factors", "block_combined_values.csv"), row.names = FALSE)

