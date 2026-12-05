## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

# Usage:
# Rscript 17_postgwas_quantitative_followup.R [RUN_DIR] [SUPDIR] [PCSET] [SCOPE] [BASE_PREFIX] [OUT_SUBDIR] [P_COL] [TOP_N] [P_THRESHOLD] [WINDOW_KB] [LEAD_FILE]
#
# Example:
# Rscript 17_postgwas_quantitative_followup.R \
#   $PROJECT_DIR/Imputation/skin_models_gemma \
#   $PROJECT_DIR/supporting_files/skin_models_gemma \
#   pc3 full203 skin_base_203_pc3 postgwas_quant pc_wald 10 1e-5 1000 NA

run_dir <- if (length(args) >= 1) args[1] else paste0(PROJECT_DIR, "/Imputation/skin_models_gemma")
supdir  <- if (length(args) >= 2) args[2] else paste0(PROJECT_DIR, "/supporting_files/skin_models_gemma")
pcset   <- if (length(args) >= 3) args[3] else "pc3"
scope   <- if (length(args) >= 4) args[4] else "full203"
base_prefix <- if (length(args) >= 5) args[5] else "skin_base_203_pc3"
out_subdir <- if (length(args) >= 6) args[6] else paste0("postgwas_quant_", base_prefix)
p_col <- if (length(args) >= 7) args[7] else "p_wald"
top_n <- if (length(args) >= 8) as.integer(args[8]) else 10L
p_threshold <- if (length(args) >= 9) as.numeric(args[9]) else 1e-5
window_kb <- if (length(args) >= 10) as.numeric(args[10]) else 1000
lead_file <- if (length(args) >= 11) args[11] else NA_character_

if (is.na(top_n) || top_n < 1) stop("TOP_N must be >= 1")
if (is.na(window_kb) || window_kb <= 0) stop("WINDOW_KB must be > 0")

suppressPackageStartupMessages({
  pkgs <- c("data.table", "ggplot2")
  for (pkg in pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      stop("Package '", pkg, "' is required. Install with install.packages('", pkg, "').")
    }
  }
})
library(data.table)
library(ggplot2)

safe_dir_create <- function(path) dir.create(path, recursive = TRUE, showWarnings = FALSE)
out_dir <- file.path(run_dir, out_subdir)
safe_dir_create(out_dir)
safe_dir_create(file.path(out_dir, "tables"))
safe_dir_create(file.path(out_dir, "heatmap"))
safe_dir_create(file.path(out_dir, "forestplots_png"))
safe_dir_create(file.path(out_dir, "scatter"))

read_manifest <- function(f) fread(f, sep = "\t", header = TRUE, data.table = FALSE)

if (scope == "scan") {
  stop("SCOPE=scan is not supported in this script because model metadata are needed for attenuation plots.")
}
manifest_files <- switch(
  scope,
  "core207" = file.path(supdir, paste0("manifest_core207_", pcset, ".tsv")),
  "full203" = file.path(supdir, paste0("manifest_full203_", pcset, ".tsv")),
  "all" = c(
    file.path(supdir, paste0("manifest_core207_", pcset, ".tsv")),
    file.path(supdir, paste0("manifest_full203_", pcset, ".tsv"))
  ),
  stop("scope must be one of: core207, full203, all")
)
missing_manifest <- manifest_files[!file.exists(manifest_files)]
if (length(missing_manifest) > 0) stop("Missing manifest file(s): ", paste(missing_manifest, collapse = ", "))
manifest <- rbindlist(lapply(manifest_files, read_manifest), fill = TRUE)
manifest <- manifest[!duplicated(manifest$output_prefix), , drop = FALSE]

assoc_path_for_prefix <- function(prefix) {
  candidates <- c(
    file.path(run_dir, "output", paste0(prefix, ".assoc.txt")),
    file.path(run_dir, "output", paste0(prefix, ".lmm.assoc.txt")),
    file.path(run_dir, paste0(prefix, ".assoc.txt")),
    file.path(run_dir, paste0(prefix, ".lmm.assoc.txt"))
  )
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

infer_outcome <- function(n) {
  n <- as.integer(n)
  if (n == 1) return("Skin")
  if (n == 2) return("log2(Plasma)")
  if (n == 3) return("Discordance")
  "Unknown"
}

pretty_model <- function(x) {
  map <- c(
    skin_base_203 = "Base",
    plasma_base_203 = "Plasma base",
    skin_on_plasma_203 = "+ Plasma",
    skin_frac_lycopene_203 = "+ frac lycopene",
    skin_plasma_frac_lycopene_203 = "+ Plasma + frac lycopene",
    skin_food_203 = "+ Food",
    skin_BMI_203 = "+ BMI",
    skin_cholesterol_203 = "+ Cholesterol",
    skin_Hb_203 = "+ Hb",
    skin_melanin_203 = "+ Melanin",
    skin_Hb_melanin_203 = "+ Hb + Melanin",
    skin_BMI_cholesterol_203 = "+ BMI + Cholesterol",
    skin_full_no_plasma_203 = "Full no plasma",
    skin_full_with_plasma_203 = "Full with plasma",
    discordance_base_203 = "Discordance base",
    skin_base_207 = "Base",
    plasma_base_207 = "Plasma base",
    skin_on_plasma_207 = "+ Plasma",
    discordance_base_207 = "Discordance base",
    skin_frac_lycopene_207 = "+ frac lycopene",
    skin_plasma_frac_lycopene_207 = "+ Plasma + frac lycopene"
  )
  out <- unname(map[x])
  out[is.na(out)] <- x[is.na(out)]
  out
}

model_order_default <- c(
  "skin_base_203", "skin_on_plasma_203", "skin_frac_lycopene_203", "skin_plasma_frac_lycopene_203", "skin_food_203", "skin_BMI_203", "skin_cholesterol_203",
  "skin_Hb_203", "skin_melanin_203", "skin_Hb_melanin_203", "skin_BMI_cholesterol_203",
  "skin_full_no_plasma_203", "skin_full_with_plasma_203",
  "skin_base_207", "skin_on_plasma_207", "skin_frac_lycopene_207", "skin_plasma_frac_lycopene_207"
)

base_row <- manifest[manifest$output_prefix == base_prefix, , drop = FALSE]
if (nrow(base_row) != 1) stop("BASE_PREFIX not found uniquely in manifest: ", base_prefix)
base_subset <- base_row$subset[1]
base_model <- base_row$model[1]
base_assoc <- assoc_path_for_prefix(base_prefix)
if (is.na(base_assoc)) stop("Base association file not found for ", base_prefix)

wanted_cols <- c("chr", "rs", "ps", "allele1", "allele0", "af", "beta", "se", "p_wald", "p_lrt", "p_score")
read_assoc_select <- function(path, keep_rs = NULL, pcols_only = FALSE) {
  hdr <- names(fread(path, nrows = 0, showProgress = FALSE))
  keep <- intersect(wanted_cols, hdr)
  dt <- fread(path, select = keep, showProgress = FALSE)
  if (!is.null(keep_rs)) dt <- dt[rs %in% keep_rs]
  dt
}

base_dt <- read_assoc_select(base_assoc)
if (!(p_col %in% names(base_dt))) stop("P-value column not found in base association file: ", p_col)
base_dt[, p_use := suppressWarnings(as.numeric(get(p_col)))]
base_dt <- base_dt[is.finite(p_use) & !is.na(p_use) & p_use > 0 & p_use <= 1]
base_dt[, chr_num := suppressWarnings(as.numeric(gsub("^chr", "", as.character(chr), ignore.case = TRUE)))]
base_dt[, bp_num := suppressWarnings(as.numeric(ps))]
setorder(base_dt, p_use, na.last = TRUE)

select_leads <- function(dt, top_n = 10L, window_kb = 1000) {
  if (nrow(dt) == 0) return(dt)
  selected_idx <- integer(0)
  occupied <- data.table(chr_num = numeric(0), start = numeric(0), end = numeric(0))
  half_window <- window_kb * 1000 / 2
  for (i in seq_len(nrow(dt))) {
    chr_i <- dt$chr_num[i]
    bp_i  <- dt$bp_num[i]
    if (!is.finite(chr_i) || !is.finite(bp_i)) next
    hit <- occupied[chr_num == chr_i & start <= bp_i & end >= bp_i]
    if (nrow(hit) == 0) {
      selected_idx <- c(selected_idx, i)
      occupied <- rbind(occupied, data.table(chr_num = chr_i, start = bp_i - half_window, end = bp_i + half_window))
      if (length(selected_idx) >= top_n) break
    }
  }
  dt[selected_idx]
}

if (!is.na(lead_file) && nzchar(lead_file) && lead_file != "NA") {
  lead_tbl <- fread(lead_file)
  if (!("rs" %in% names(lead_tbl))) names(lead_tbl)[1] <- "rs"
  lead_dt <- merge(lead_tbl[, .(rs)], base_dt, by = "rs", all.x = TRUE, sort = FALSE)
  lead_dt[, lead_rank := seq_len(.N)]
} else {
  candidates <- base_dt[p_use <= p_threshold]
  if (nrow(candidates) == 0) candidates <- base_dt
  lead_dt <- select_leads(candidates, top_n = top_n, window_kb = window_kb)
  lead_dt[, lead_rank := seq_len(.N)]
}

if (nrow(lead_dt) == 0) stop("No lead SNPs selected.")
lead_dt[, lead_label := paste0("#", lead_rank, " ", rs)]
fwrite(lead_dt[, .(lead_rank, lead_label, chr, ps, rs, allele1, allele0, af, beta, se, p_use)],
       file.path(out_dir, "tables", "lead_snps_selected.tsv"), sep = "\t")

# Extract lead SNPs from every model in the requested scope.
extract_rows <- list()
for (i in seq_len(nrow(manifest))) {
  row <- manifest[i, , drop = FALSE]
  assoc_file <- assoc_path_for_prefix(row$output_prefix)
  if (is.na(assoc_file)) next
  dt <- read_assoc_select(assoc_file, keep_rs = lead_dt$rs)
  if (nrow(dt) == 0) next
  dt[, output_prefix := row$output_prefix]
  dt[, model := row$model]
  dt[, subset := row$subset]
  dt[, phenotype_n := row$phenotype_n]
  dt[, outcome := infer_outcome(row$phenotype_n)]
  extract_rows[[length(extract_rows) + 1]] <- dt
}
all_leads <- rbindlist(extract_rows, fill = TRUE)
all_leads <- merge(lead_dt[, .(rs, lead_rank, lead_label)], all_leads, by = "rs", all.y = TRUE)
fwrite(all_leads, file.path(out_dir, "tables", "lead_snps_all_models.tsv"), sep = "\t")

# Heatmap: attenuation across skin models within the same subset as BASE_PREFIX.
skin_dt <- all_leads[subset == base_subset & outcome == "Skin"]
ref_dt <- skin_dt[output_prefix == base_prefix, .(rs, beta_ref = beta, p_ref = get(p_col))]
heat_dt <- merge(skin_dt, ref_dt, by = "rs", all.x = TRUE)
heat_dt[, pct_attenuation := ifelse(is.na(beta_ref) | beta_ref == 0, NA_real_, 100 * (1 - abs(beta) / abs(beta_ref)))]
heat_dt[, pct_att_clip := pmax(pmin(pct_attenuation, 150), -150)]
heat_dt[, model_label := pretty_model(model)]
model_levels <- model_order_default[model_order_default %in% unique(heat_dt$model)]
if (length(model_levels) == 0) model_levels <- unique(heat_dt$model)
heat_dt[, model_label := factor(model_label, levels = pretty_model(model_levels))]
lead_levels <- lead_dt[order(lead_rank), lead_label]
heat_dt[, lead_label := factor(lead_label, levels = rev(lead_levels))]
fwrite(heat_dt[, .(lead_rank, lead_label, rs, model, output_prefix, beta_ref, beta, se, p = get(p_col), pct_attenuation)],
       file.path(out_dir, "tables", "lead_snps_attenuation_matrix.tsv"), sep = "\t")

p_heat <- ggplot(heat_dt, aes(x = model_label, y = lead_label, fill = pct_att_clip)) +
  geom_tile(color = "grey85") +
  geom_text(aes(label = ifelse(is.finite(pct_attenuation), sprintf("%.0f", pct_attenuation), "")), size = 3) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0,
                       name = "% attenuation", limits = c(-150, 150)) +
  labs(title = paste0("Lead-SNP attenuation across skin models (", base_subset, ", ", pcset, ")"),
       subtitle = paste0("Reference model: ", base_prefix, "; positive values indicate weaker absolute effects than the base model"),
       x = NULL, y = NULL) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank())

ggsave(file.path(out_dir, "heatmap", "lead_snps_attenuation_heatmap.pdf"), p_heat, width = 11, height = max(4, 0.45 * nrow(lead_dt) + 2))
ggsave(file.path(out_dir, "heatmap", "lead_snps_attenuation_heatmap.png"), p_heat, width = 11, height = max(4, 0.45 * nrow(lead_dt) + 2), dpi = 300)

# Forest plots for each top SNP across skin models on the comparable subset.
forest_dt <- heat_dt[!is.na(model_label)]
forest_dt[, ci_lo := beta - 1.96 * se]
forest_dt[, ci_hi := beta + 1.96 * se]
forest_dt[, model_label := factor(model_label, levels = rev(pretty_model(model_levels)))]

pdf(file.path(out_dir, "forestplots_png", "lead_snps_forestplots_all.pdf"), width = 8, height = 5)
for (rs_i in lead_dt$rs) {
  dd <- forest_dt[rs == rs_i]
  if (nrow(dd) == 0) next
  base_p <- dd[output_prefix == base_prefix, get(p_col)][1]
  title_txt <- paste0(rs_i, " (", dd$chr[1], ":", dd$ps[1], ")")
  p_forest <- ggplot(dd, aes(x = beta, y = model_label)) +
    geom_vline(xintercept = 0, linetype = 2, color = "grey50") +
    geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.15) +
    geom_point(size = 2) +
    labs(title = title_txt,
         subtitle = paste0("Skin-model effects; base ", p_col, " = ", signif(base_p, 3)),
         x = "Beta (same skin outcome scale across models)", y = NULL) +
    theme_bw(base_size = 11)
  print(p_forest)
  ggsave(file.path(out_dir, "forestplots_png", paste0("forest_", rs_i, ".png")), p_forest, width = 8, height = 5, dpi = 300)
}
dev.off()

# Skin-versus-plasma comparison using standardized betas from the same subset.
plasma_prefix <- sub("^skin_base", "plasma_base", base_prefix)
skin_base_dt <- all_leads[output_prefix == base_prefix, .(rs, chr, ps, beta_skin = beta, se_skin = se, p_skin = get(p_col), lead_rank, lead_label)]
plasma_base_dt <- all_leads[output_prefix == plasma_prefix, .(rs, beta_plasma = beta, se_plasma = se, p_plasma = get(p_col))]
if (nrow(plasma_base_dt) > 0) {
  comp_dt <- merge(skin_base_dt, plasma_base_dt, by = "rs", all.x = TRUE)
  pheno_file <- file.path(supdir, paste0("phenotypes_", base_subset, ".support.tsv"))
  if (!file.exists(pheno_file)) stop("Phenotype support file not found: ", pheno_file)
  pheno <- fread(pheno_file)
  if (!all(c("skincarotenoid", "log2_plasma") %in% names(pheno))) {
    stop("Phenotype support file must contain skincarotenoid and log2_plasma columns.")
  }
  sd_skin <- sd(pheno$skincarotenoid, na.rm = TRUE)
  sd_plasma <- sd(pheno$log2_plasma, na.rm = TRUE)
  comp_dt[, beta_skin_std := beta_skin / sd_skin]
  comp_dt[, beta_plasma_std := beta_plasma / sd_plasma]
  comp_dt[, same_direction := sign(beta_skin_std) == sign(beta_plasma_std)]
  fwrite(comp_dt, file.path(out_dir, "tables", "skin_vs_plasma_standardized_effects.tsv"), sep = "\t")

  p_scatter <- ggplot(comp_dt, aes(x = beta_plasma_std, y = beta_skin_std, label = rs)) +
    geom_hline(yintercept = 0, linetype = 2, color = "grey60") +
    geom_vline(xintercept = 0, linetype = 2, color = "grey60") +
    geom_abline(intercept = 0, slope = 1, linetype = 3, color = "grey40") +
    geom_point(size = 2) +
    geom_text(size = 3, vjust = -0.5, check_overlap = TRUE) +
    labs(title = paste0("Skin-vs-plasma standardized SNP effects (", base_subset, ", ", pcset, ")"),
         subtitle = paste0("x = plasma base (", plasma_prefix, "); y = skin base (", base_prefix, ")"),
         x = "Standardized beta in plasma",
         y = "Standardized beta in skin") +
    theme_bw(base_size = 11)
  ggsave(file.path(out_dir, "scatter", "skin_vs_plasma_standardized_effects.pdf"), p_scatter, width = 7, height = 6)
  ggsave(file.path(out_dir, "scatter", "skin_vs_plasma_standardized_effects.png"), p_scatter, width = 7, height = 6, dpi = 300)
}

cat("Wrote lead-SNP tables and plots under", out_dir, "\n")
