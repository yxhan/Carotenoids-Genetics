## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
####################################################################################################
################ plot public database allele frequency for selected SNPs ############################
####################################################################################################

setwd(CAROT_WORKDIR)
workdir = getwd()

list.files("./SNPnexus/skin_covar2_inflated", pattern = ".xlsx", all.files = T)

library(readxl)
library(ggplot2)
library(grid)

####################################### below section is testing with all of the available AF ######################################
# infile = "./SNPnexus/skin_covar2_inflated/SNP_covar2_only_AF_gnomad_genomes.xlsx"
# outfile = "./SNPnexus/skin_covar2_inflated/SNP_covar2_only_AF_gnomad_genomes_scatter.pdf"

infile = "./SNPnexus/skin_covar2_inflated/SNP_covar2_only_AF_gnomad_genomes_1e-7.xlsx"
outfile = "./SNPnexus/skin_covar2_inflated/SNP_covar2_only_AF_gnomad_genomes_1e-7_scatter.pdf"

dat <- as.data.frame(read_excel(infile, sheet = 1))

# Columns in the Excel are:
# ID, AFR Frequency, AMI Frequency, AMR Frequency, ASJ Frequency,
# EAS Frequency, FIN Frequency, MID Frequency, NFE Frequency,
# Remaining Frequency, SAS Frequency

names(dat) <- gsub(" Frequency", "", names(dat))

pop_cols <- setdiff(names(dat), "ID")

# Convert "None" or other non-numeric values to NA
for (x in pop_cols) {
  dat[[x]] <- suppressWarnings(as.numeric(dat[[x]]))
}

# Long format for plotting
dat_long <- reshape(
  dat,
  varying = pop_cols,
  v.names = "AF",
  timevar = "Population",
  times = pop_cols,
  direction = "long"
)

dat_long <- dat_long[!is.na(dat_long$AF), ]

# Keep SNP order as in the Excel file
dat_long$ID <- factor(dat_long$ID, levels = unique(dat$ID))
dat_long$Population <- factor(dat_long$Population, levels = pop_cols)

# Use raw gnomAD allele frequency.
# If you want a 0-0.5 MAF-style plot instead, change plot_as_maf to TRUE.
plot_as_maf <- FALSE

if (plot_as_maf) {
  dat_long$Frequency <- pmin(dat_long$AF, 1 - dat_long$AF)
  ylab_text <- "Minor allele frequency"
  ymax <- 0.5
} else {
  dat_long$Frequency <- dat_long$AF
  ylab_text <- "Allele frequency"
  ymax <- 1
}

p <- ggplot(
  dat_long,
  aes(x = ID, y = Frequency, color = Population, shape = Population)
) +
  geom_point(
    size = 1.5,
    alpha = 0.9,
    position = position_dodge(width = 0.55)
  ) +
  scale_shape_manual(values = rep(18, length(pop_cols))) +
  scale_y_continuous(
    limits = c(0, ymax),
    breaks = seq(0, ymax, by = 0.1)
  ) +
  labs(
    x = NULL,
    y = ylab_text,
    color = "gnomAD population",
    shape = "gnomAD population"
  ) +
  theme_classic() +
  theme(
    legend.position = "top",
    axis.text.x = element_text(
      angle = 90,
      hjust = 1,
      vjust = 0.5,
      size = 4
    ),
    axis.title.y = element_text(size = 12),
    axis.text.y = element_text(size = 10),
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 9)
  )

ggsave(
  outfile,
  p,
  width = max(10, length(unique(dat$ID)) * 0.06),
  height = 4.5,
  limitsize = FALSE
)

cat("Plot written to:\n", outfile, "\n")

####################################### above section is testing with all of the available AF ######################################
#gnomAD dataset
infile = "./SNPnexus/skin_covar2_inflated/SNP_covar2_only_AF_gnomad_genomes_1e-7_reduced.xlsx"
outfile = "./SNPnexus/skin_covar2_inflated/SNP_covar2_only_AF_gnomad_genomes_1e-7_reduced_scatter.pdf"

# ALFA dataset: SNP_covar2_only_AF_ALFA_1e-7_reduced
infile = "./SNPnexus/skin_covar2_inflated/SNP_covar2_only_AF_ALFA_1e-7_reduced.xlsx"
outfile = "./SNPnexus/skin_covar2_inflated/SNP_covar2_only_AF_ALFA_1e-7_reduced_scatter.pdf"


infile = "./SNPnexus/skin_covar2_inflated/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn.skincarotenoids_PLINK_covar2_inflated_1e-7.xlsx"
outfile = "./SNPnexus/skin_covar2_inflated/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn.skincarotenoids_PLINK_covar2_inflated_1e-7_scatter.pdf"


base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 9),
    axis.title = element_text(size = 9),
    axis.text = element_text(size = 7, color = "black"),
    plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
    legend.position = "top",
    legend.direction = "horizontal",
    legend.key.size = unit(1, "mm"),
    legend.spacing.y = unit(1, "mm"),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    legend.background = element_rect(fill = NA, color = NA),
    legend.box.background = element_rect(fill = NA, color = NA),
    plot.margin = margin(t = 4, r = 6, b = 4, l = 6, unit = "pt"),
    panel.border = element_blank()
  )

dat <- as.data.frame(read_excel(infile, sheet = 1))

names(dat) <- gsub(" Frequency", "", names(dat))

pop_cols <- setdiff(names(dat), "ID")

for (x in pop_cols) {
  dat[[x]] <- suppressWarnings(as.numeric(dat[[x]]))
}

dat_long <- reshape(
  dat,
  varying = pop_cols,
  v.names = "AF",
  timevar = "Population",
  times = pop_cols,
  direction = "long"
)

dat_long <- dat_long[!is.na(dat_long$AF), ]

dat_long$ID <- factor(dat_long$ID, levels = unique(dat$ID))
dat_long$Population <- factor(dat_long$Population, levels = pop_cols)

# Keep FALSE for ancestry interpretation.
# TRUE would convert AF to MAF and may hide direction of ancestry difference.
plot_as_maf <- FALSE

if (plot_as_maf) {
  dat_long$Frequency <- pmin(dat_long$AF, 1 - dat_long$AF)
  ylab_text <- "Minor allele frequency"
} else {
  dat_long$Frequency <- dat_long$AF
  ylab_text <- "Allele Frequency"
}

p <- ggplot(
  dat_long,
  aes(x = ID, y = Frequency, color = Population)
) +
  geom_point(
    shape = 18,
    size = 1.3,
    alpha = 0.9,
    position = position_dodge(width = 0.45)
  ) +
  scale_color_viridis_d(name = "gnomAD population", option = "D") +
  #scale_color_viridis_d(name = "ALFA population", option = "D") +
  #scale_color_viridis_d(name = "Race & Ethnicity", option = "D") +
  labs(
    x = NULL,
    y = ylab_text,
  ) +
  base_theme_nc +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 4)
  ) +
  guides(color = guide_legend(nrow = 1, byrow = TRUE))

ggsave(
  outfile,
  p,
  width = max(8, length(unique(dat_long$ID)) * 0.06),
  height = 3.2,
  limitsize = FALSE
)

cat("gnomAD AF plot written to:\n", outfile, "\n")

####################################################################################################
################ AF / MAF heatmap from wide frequency file #########################################
####################################################################################################
library(readxl)
library(ggplot2)
library(grid)

base_theme_nc <- theme_classic() +
  theme(
    text = element_text(family = "Helvetica", size = 8),
    axis.title = element_text(size = 8),
    axis.text = element_text(size = 7, color = "black"),
    plot.title = element_text(size = 9, hjust = 0.5, face = "bold"),
    legend.position = "right",
    legend.direction = "vertical",
    legend.key.size = unit(2, "mm"),
    legend.spacing.y = unit(1, "mm"),
    legend.text = element_text(size = 7),
    legend.title = element_text(size = 7),
    legend.background = element_rect(fill = NA, color = NA),
    legend.box.background = element_rect(fill = NA, color = NA),
    plot.margin = margin(t = 4, r = 6, b = 4, l = 6, unit = "pt"),
    panel.border = element_blank()
  )

# Helper functions
read_freq_file <- function(infile) {
  if (grepl("\\.xlsx$", infile, ignore.case = TRUE)) {
    dat <- as.data.frame(read_excel(infile, sheet = 1))
  } else {
    dat <- read.table(
      infile,
      header = TRUE,
      sep = "\t",
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
  }
  
  if (!("ID" %in% names(dat))) {
    stop("Input file must contain an ID column: ", infile)
  }
  
  return(dat)
}

parse_chr_bp <- function(id) {
  id0 <- gsub("^chr", "", as.character(id), ignore.case = TRUE)
  
  chr <- sub(":.*$", "", id0)
  bp <- sub("^[^:]+:", "", id0)
  bp <- sub(":.*$", "", bp)
  
  chr_num <- suppressWarnings(as.integer(chr))
  chr_num[toupper(chr) == "X"] <- 23
  chr_num[toupper(chr) == "Y"] <- 24
  chr_num[toupper(chr) %in% c("M", "MT")] <- 25
  
  bp_num <- suppressWarnings(as.integer(bp))
  
  data.frame(
    CHR_num = chr_num,
    BP = bp_num,
    stringsAsFactors = FALSE
  )
}

add_chr_prefix <- function(id) {
  id <- as.character(id)
  ifelse(grepl("^chr", id, ignore.case = TRUE), id, paste0("chr", id))
}

plot_freq_heatmap <- function(infile,
                              outfile,
                              keep_groups,
                              title_text = NULL,
                              fill_title = "Allele frequency",
                              fill_limits = c(0, 1),
                              show_snp_labels = FALSE) {
  
  dat <- read_freq_file(infile)
  
  dat$ID <- add_chr_prefix(dat$ID)
  
  chr_bp <- parse_chr_bp(dat$ID)
  dat$CHR_num <- chr_bp$CHR_num
  dat$BP <- chr_bp$BP
  
  dat <- dat[order(dat$CHR_num, dat$BP, dat$ID), ]
  
  # Frequency columns may be either:
  #   EAS Frequency, SAS Frequency, ...
  # or:
  #   Asian, Hispanic, Non-Hispanic Black, Non-Hispanic White
  candidate_cols <- setdiff(names(dat), c("ID", "CHR_num", "BP"))
  
  group_names <- gsub(" Frequency$", "", candidate_cols)
  
  keep_idx <- group_names %in% keep_groups
  freq_cols <- candidate_cols[keep_idx]
  groups <- group_names[keep_idx]
  
  missing_groups <- setdiff(keep_groups, groups)
  
  if (length(missing_groups) > 0) {
    warning(
      "These requested groups were not found in ",
      infile,
      ": ",
      paste(missing_groups, collapse = ", ")
    )
  }
  
  if (length(freq_cols) == 0) {
    stop("No matching frequency columns found in: ", infile)
  }
  
  # Keep requested group order
  group_order <- keep_groups[keep_groups %in% groups]
  
  dat_long <- do.call(
    rbind,
    lapply(seq_along(freq_cols), function(k) {
      data.frame(
        ID = dat$ID,
        CHR_num = dat$CHR_num,
        BP = dat$BP,
        Group = groups[k],
        Frequency = suppressWarnings(as.numeric(dat[[freq_cols[k]]])),
        stringsAsFactors = FALSE
      )
    })
  )
  
  dat_long <- dat_long[!is.na(dat_long$Frequency), ]
  
  dat_long$ID <- factor(dat_long$ID, levels = dat$ID)
  
  # Reverse levels so the first group in group_order appears at the top
  dat_long$Group <- factor(dat_long$Group, levels = rev(group_order))
  
  # Chromosome labels for x-axis
  chr_label <- paste0("chr", dat$CHR_num)
  chr_rle <- rle(chr_label)
  chr_end <- cumsum(chr_rle$lengths)
  chr_start <- c(1, head(chr_end, -1) + 1)
  chr_mid <- round((chr_start + chr_end) / 2)
  
  chr_breaks <- dat$ID[chr_mid]
  chr_labels <- chr_rle$values
  chr_boundaries <- chr_end[-length(chr_end)] + 0.5
  
  if (show_snp_labels) {
    x_scale <- scale_x_discrete(drop = FALSE)
    x_text <- element_text(angle = 90, hjust = 1, vjust = 0.5, size = 3)
    x_ticks <- element_line(linewidth = 0.2)
  } else {
    x_scale <- scale_x_discrete(
      breaks = chr_breaks,
      labels = chr_labels,
      drop = FALSE
    )
    x_text <- element_text(size = 6)
    x_ticks <- element_blank()
  }
  
  p <- ggplot(
    dat_long,
    aes(x = ID, y = Group, fill = Frequency)
  ) +
    geom_tile(width = 0.95, height = 0.9) +
    geom_vline(
      xintercept = chr_boundaries,
      linewidth = 0.15,
      color = "white"
    ) +
    scale_fill_viridis_c(
      name = fill_title,
      option = "D",
      limits = fill_limits,
      na.value = "grey90"
    ) +
    x_scale +
    labs(
      x = NULL,
      y = NULL,
      title = title_text
    ) +
    base_theme_nc +
    theme(
      axis.text.x = x_text,
      axis.ticks.x = x_ticks,
      axis.text.y = element_text(size = 7),
      axis.line = element_blank(),
      panel.grid = element_blank()
    )
  
  if (!dir.exists(dirname(outfile))) {
    dir.create(dirname(outfile), recursive = TRUE)
  }
  
  ggsave(
    outfile,
    p,
    width = max(7.5, length(unique(dat$ID)) * 0.055),
    height = max(2.2, length(group_order) * 0.35 + 1.3),
    limitsize = FALSE
  )
  
  cat("Heatmap written to:\n", outfile, "\n")
}


# gnomAD dataset

infile <- "./SNPnexus/skin_covar2_inflated/SNP_covar2_only_AF_gnomad_genomes_1e-7_reduced.xlsx"
outfile <- "./SNPnexus/skin_covar2_inflated/SNP_covar2_only_AF_gnomad_genomes_1e-7_reduced_heatmap.pdf"

plot_freq_heatmap(
  infile = infile,
  outfile = outfile,
  keep_groups = c("EAS", "SAS", "AMR", "AFR", "NFE"),
  title_text = "gnomAD",
  fill_title = "Allele frequency",
  fill_limits = c(0, 1),
  show_snp_labels = FALSE
)

# ALFA dataset
infile <- "./SNPnexus/skin_covar2_inflated/SNP_covar2_only_AF_ALFA_1e-7_reduced.xlsx"
outfile <- "./SNPnexus/skin_covar2_inflated/SNP_covar2_only_AF_ALFA_1e-7_reduced_heatmap.pdf"

plot_freq_heatmap(
  infile = infile,
  outfile = outfile,
  keep_groups = c("EAS", "SAS", "LAC", "LEN", "AFA", "AFR", "EUR"),
  title_text = "ALFA",
  fill_title = "Allele frequency",
  fill_limits = c(0, 1),
  show_snp_labels = FALSE
)

# Study cohort
infile <- "./SNPnexus/skin_covar2_inflated/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn.skincarotenoids_PLINK_covar2_inflated_1e-7.xlsx"
outfile <- "./SNPnexus/skin_covar2_inflated/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn.skincarotenoids_PLINK_covar2_inflated_1e-7_heatmap.pdf"

plot_freq_heatmap(
  infile = infile,
  outfile = outfile,
  keep_groups = c(
    "Asian",
    "Hispanic",
    "Non-Hispanic Black",
    "Non-Hispanic White"
  ),
  title_text = "Study cohort",
  fill_title = "Minor allele frequency",
  fill_limits = c(0, 0.5),
  show_snp_labels = FALSE
)

