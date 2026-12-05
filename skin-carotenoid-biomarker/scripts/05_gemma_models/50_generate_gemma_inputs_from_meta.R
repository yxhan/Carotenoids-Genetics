## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
meta_file <- if (length(args) >= 1) args[1] else paste0(PROJECT_DIR, "/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_fraction_discordance_mds1-6_207.csv")
fam_file  <- if (length(args) >= 2) args[2] else paste0(PROJECT_DIR, "/Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.fam")
outdir    <- if (length(args) >= 3) args[3] else paste0(PROJECT_DIR, "/supporting_files/skin_models_gemma")

safe_dir_create <- function(path) dir.create(path, recursive = TRUE, showWarnings = FALSE)
safe_dir_create(outdir)

meta <- read.csv(meta_file, stringsAsFactors = FALSE, check.names = FALSE)
fam  <- read.table(fam_file, header = FALSE, stringsAsFactors = FALSE, check.names = FALSE)
if (ncol(fam) < 5) stop("fam file must have at least 5 columns")
if (ncol(fam) < 6) fam[[6]] <- -9
colnames(fam)[1:6] <- c("FID", "IID", "PID", "MID", "SEX", "PHENO_ORIG")

meta$FID <- as.character(meta$FID)
meta$IID <- as.character(meta$IID)
fam$FID  <- as.character(fam$FID)
fam$IID  <- as.character(fam$IID)

required_cols <- c(
  "FID", "IID", "skincarotenoid", "log2_serumcarotenoid", "discordance", "frac_lycopene",
  "log2_foodcarotenoid", "bmi", "Total_Cholesterol", "dc_hemo_index", "dc_mela_index",
  "age", "sex_screening", "site", "C1", "C2", "C3", "C4", "C5", "C6"
)
missing_cols <- setdiff(required_cols, colnames(meta))
if (length(missing_cols) > 0) {
  stop(paste("Missing required columns in metadata:", paste(missing_cols, collapse = ", ")))
}

# Align metadata to genotype sample order.
# Prefer exact FID/IID matching when available, but fall back to IID-only matching
# because phenotype tables may use sequential numeric FIDs while PLINK uses subject IDs
# as both FID and IID.
align_meta_to_fam <- function(meta, fam) {
  meta_key <- paste(meta$FID, meta$IID, sep = "__")
  fam_key  <- paste(fam$FID, fam$IID, sep = "__")

  if (!anyDuplicated(meta_key)) {
    matched_fam <- fam_key %in% meta_key
    if (sum(matched_fam) == nrow(meta)) {
      fam_sub <- fam[matched_fam, , drop = FALSE]
      idx <- match(paste(fam_sub$FID, fam_sub$IID, sep = "__"), meta_key)
      if (!any(is.na(idx))) {
        meta_aligned <- meta[idx, , drop = FALSE]
        return(list(fam_sub = fam_sub, meta_aligned = meta_aligned, match_mode = "FID_IID"))
      }
    }
  }

  if (anyDuplicated(meta$IID)) {
    dup <- unique(meta$IID[duplicated(meta$IID)])
    stop(paste("Cannot fall back to IID-only matching because metadata IID is duplicated:", paste(dup, collapse = ", ")))
  }
  if (anyDuplicated(fam$IID)) {
    dup <- unique(fam$IID[duplicated(fam$IID)])
    stop(paste("Cannot fall back to IID-only matching because fam IID is duplicated:", paste(dup, collapse = ", ")))
  }

  missing_in_fam <- setdiff(meta$IID, fam$IID)
  if (length(missing_in_fam) > 0) {
    stop(paste("Metadata IID missing from fam:", paste(missing_in_fam, collapse = ", ")))
  }

  fam_sub <- fam[fam$IID %in% meta$IID, , drop = FALSE]
  idx <- match(fam_sub$IID, meta$IID)
  if (any(is.na(idx))) {
    stop("Internal error during IID-only matching")
  }
  meta_aligned <- meta[idx, , drop = FALSE]
  list(fam_sub = fam_sub, meta_aligned = meta_aligned, match_mode = "IID_only")
}

aligned <- align_meta_to_fam(meta, fam)
fam_sub <- aligned$fam_sub
meta_aligned <- aligned$meta_aligned
match_mode <- aligned$match_mode

# Keep PLINK FID/IID columns in outputs so all downstream files align with genotype data.
extra_cols <- setdiff(colnames(meta_aligned), c("FID", "IID"))
dat <- cbind(fam_sub[, c("FID", "IID", "PID", "MID", "SEX")], meta_aligned[, extra_cols, drop = FALSE])
dat$META_FID_ORIG <- meta_aligned$FID

# Standardized variable aliases used in model manifests
# Keep original columns intact and expose cleaner aliases in support outputs if needed.
dat$log2_plasma <- dat$log2_serumcarotenoid

audit_mapping <- data.frame(
  FID = fam_sub$FID,
  IID = fam_sub$IID,
  META_FID_ORIG = meta_aligned$FID,
  stringsAsFactors = FALSE
)
write.table(audit_mapping, file = file.path(outdir, "id_mapping_audit.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE, col.names = TRUE)

base_pc3 <- c("age", "sex_screening", "site", "C1", "C2", "C3")
base_pc6 <- c(base_pc3, "C4", "C5", "C6")
core_required <- c("skincarotenoid", "log2_plasma", "discordance", "frac_lycopene", base_pc6)
full_required <- c(core_required, "log2_foodcarotenoid", "bmi", "Total_Cholesterol", "dc_hemo_index", "dc_mela_index")

is_complete <- function(df, vars) complete.cases(df[, vars, drop = FALSE])

core_rows <- is_complete(dat, core_required)
full_rows <- is_complete(dat, full_required)
food_rows <- is_complete(dat, c(core_required, "log2_foodcarotenoid"))
chol_rows <- is_complete(dat, c(core_required, "Total_Cholesterol"))

core207 <- dat[core_rows, , drop = FALSE]
full203 <- dat[full_rows, , drop = FALSE]
food205 <- dat[food_rows, , drop = FALSE]
chol205 <- dat[chol_rows, , drop = FALSE]

missing_food <- dat[is.na(dat$log2_foodcarotenoid), c("FID", "IID"), drop = FALSE]
missing_chol <- dat[is.na(dat$Total_Cholesterol), c("FID", "IID"), drop = FALSE]

write_keep <- function(df, file) {
  write.table(df[, c("FID", "IID")], file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE)
}

write_support <- function(df, vars, file) {
  out <- df[, c("FID", "IID", vars), drop = FALSE]
  write.table(out, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = TRUE)
}

write_gemma_covar <- function(df, vars, file) {
  out <- cbind(Intercept = 1, df[, vars, drop = FALSE])
  write.table(out, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE, na = "NA")
}

write_fam_with_phenotypes <- function(df, file) {
  out <- df[, c("FID", "IID", "PID", "MID", "SEX"), drop = FALSE]
  out$skin <- df$skincarotenoid
  out$plasma_log2 <- df$log2_plasma
  out$discordance <- df$discordance
  write.table(out, file = file, sep = "\t", quote = FALSE,
              row.names = FALSE, col.names = FALSE, na = "NA")
}

# Summary and audit outputs
summary_lines <- c(
  paste0("meta_file\t", meta_file),
  paste0("fam_file\t", fam_file),
  paste0("id_match_mode\t", match_mode),
  paste0("n_meta\t", nrow(meta)),
  paste0("n_fam_total\t", nrow(fam)),
  paste0("n_fam_matched_to_meta\t", nrow(fam_sub)),
  paste0("n_core207\t", nrow(core207)),
  paste0("n_food205\t", nrow(food205)),
  paste0("n_chol205\t", nrow(chol205)),
  paste0("n_full203\t", nrow(full203)),
  paste0("missing_log2_foodcarotenoid_ids\t", paste(apply(missing_food, 1, paste, collapse = ":"), collapse = ",")),
  paste0("missing_Total_Cholesterol_ids\t", paste(apply(missing_chol, 1, paste, collapse = ":"), collapse = ","))
)
writeLines(summary_lines, con = file.path(outdir, "input_summary.txt"))

var_audit <- data.frame(
  variable = c("site", "age", "sex_screening", "race_ethn", "bmi", "bodyfat", "skincarotenoid",
               "dc_mela_index", "dc_hemo_index", "Total_Cholesterol", "log2_serumcarotenoid",
               "log2_foodcarotenoid", "frac_lycopene", "discordance", paste0("C", 1:6)),
  missing_n = c(
    sum(is.na(dat$site)), sum(is.na(dat$age)), sum(is.na(dat$sex_screening)), sum(is.na(dat$race_ethn)),
    sum(is.na(dat$bmi)), sum(is.na(dat$bodyfat)), sum(is.na(dat$skincarotenoid)),
    sum(is.na(dat$dc_mela_index)), sum(is.na(dat$dc_hemo_index)), sum(is.na(dat$Total_Cholesterol)),
    sum(is.na(dat$log2_plasma)), sum(is.na(dat$log2_foodcarotenoid)), sum(is.na(dat$frac_lycopene)),
    sum(is.na(dat$discordance)), sum(is.na(dat$C1)), sum(is.na(dat$C2)), sum(is.na(dat$C3)),
    sum(is.na(dat$C4)), sum(is.na(dat$C5)), sum(is.na(dat$C6))
  ),
  stringsAsFactors = FALSE
)
write.table(var_audit, file = file.path(outdir, "variable_audit.tsv"), sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = TRUE)

# Keep files and phenotype-bearing fam files
write_keep(core207, file.path(outdir, "keep_core207.txt"))
write_keep(full203, file.path(outdir, "keep_full203.txt"))
write_fam_with_phenotypes(core207, file.path(outdir, "fam_core207.gemma.fam"))
write_fam_with_phenotypes(full203, file.path(outdir, "fam_full203.gemma.fam"))
write_support(core207, c("skincarotenoid", "log2_plasma", "discordance", "frac_lycopene"),
              file.path(outdir, "phenotypes_core207.support.tsv"))
write_support(full203, c("skincarotenoid", "log2_plasma", "discordance", "frac_lycopene", "log2_foodcarotenoid", "bmi", "Total_Cholesterol", "dc_hemo_index", "dc_mela_index"),
              file.path(outdir, "phenotypes_full203.support.tsv"))

# PC-set testing covariates on the 207-person core subset
write_support(core207, base_pc3, file.path(outdir, "covar_pc3_core207_base.support.tsv"))
write_support(core207, base_pc6, file.path(outdir, "covar_pc6_core207_base.support.tsv"))
write_gemma_covar(core207, base_pc3, file.path(outdir, "covar_pc3_core207_base.gemma.txt"))
write_gemma_covar(core207, base_pc6, file.path(outdir, "covar_pc6_core207_base.gemma.txt"))

core207_specs <- list(
  skin_base_207 = list(pheno_n = 1, extras = character(0), rationale = "Maximum-N discovery scan for total genetic effects on skin carotenoids."),
  plasma_base_207 = list(pheno_n = 2, extras = character(0), rationale = "Maximum-N discovery scan for total genetic effects on log2 plasma carotenoids."),
  skin_on_plasma_207 = list(pheno_n = 1, extras = c("log2_plasma"), rationale = "Maximum-N cross-phenotype model for skin beyond plasma burden."),
  discordance_base_207 = list(pheno_n = 3, extras = character(0), rationale = "Maximum-N GWAS of the precomputed discordance phenotype."),
  skin_frac_lycopene_207 = list(pheno_n = 1, extras = c("frac_lycopene"), rationale = "Sensitivity model motivated by Figure 2 composition analysis."),
  skin_plasma_frac_lycopene_207 = list(pheno_n = 1, extras = c("log2_plasma", "frac_lycopene"), rationale = "Stringent composition-adjusted skin-specific sensitivity model.")
)

full203_specs <- list(
  skin_base_203 = list(pheno_n = 1, extras = character(0), rationale = "Anchor model on the 203 complete-case subset for fair comparison across all conditioning models."),
  plasma_base_203 = list(pheno_n = 2, extras = character(0), rationale = "Comparable-sample plasma GWAS on the 203 complete-case subset."),
  skin_on_plasma_203 = list(pheno_n = 1, extras = c("log2_plasma"), rationale = "Primary cross-phenotype model for skin beyond plasma on the full 203-person comparable subset."),
  skin_food_203 = list(pheno_n = 1, extras = c("log2_foodcarotenoid"), rationale = "Diet-adjusted model testing intake-related attenuation."),
  skin_BMI_203 = list(pheno_n = 1, extras = c("bmi"), rationale = "Adiposity/storage pathway model."),
  skin_cholesterol_203 = list(pheno_n = 1, extras = c("Total_Cholesterol"), rationale = "Lipid transport pathway model."),
  skin_Hb_203 = list(pheno_n = 1, extras = c("dc_hemo_index"), rationale = "Hemoglobin/optical pathway model."),
  skin_melanin_203 = list(pheno_n = 1, extras = c("dc_mela_index"), rationale = "Melanin/pigmentation pathway model."),
  skin_Hb_melanin_203 = list(pheno_n = 1, extras = c("dc_hemo_index", "dc_mela_index"), rationale = "Combined optical pathway model."),
  skin_BMI_cholesterol_203 = list(pheno_n = 1, extras = c("bmi", "Total_Cholesterol"), rationale = "Combined metabolic pathway model."),
  skin_full_no_plasma_203 = list(pheno_n = 1, extras = c("log2_foodcarotenoid", "bmi", "Total_Cholesterol", "dc_hemo_index", "dc_mela_index"), rationale = "Full non-plasma conditioning model across dietary, metabolic, and optical host factors."),
  skin_full_with_plasma_203 = list(pheno_n = 1, extras = c("log2_plasma", "log2_foodcarotenoid", "bmi", "Total_Cholesterol", "dc_hemo_index", "dc_mela_index"), rationale = "Strictest skin-specific model conditioning on plasma plus measured host factors."),
  discordance_base_203 = list(pheno_n = 3, extras = character(0), rationale = "Optional comparable-sample GWAS of discordance on the full 203-person ladder subset.")
)

write_manifest_set <- function(df, specs, base_vars, tag, subset_label, outdir) {
  manifest <- data.frame(
    model = character(0),
    subset = character(0),
    phenotype_n = integer(0),
    covariate_file = character(0),
    output_prefix = character(0),
    stringsAsFactors = FALSE
  )
  plan <- data.frame(
    model = character(0),
    subset = character(0),
    outcome = character(0),
    covariates = character(0),
    rationale = character(0),
    stringsAsFactors = FALSE
  )

  for (nm in names(specs)) {
    vars <- unique(c(base_vars, specs[[nm]]$extras))
    support_file <- file.path(outdir, paste0("covar_", nm, "_", tag, ".support.tsv"))
    gemma_file   <- file.path(outdir, paste0("covar_", nm, "_", tag, ".gemma.txt"))
    write_support(df, vars, support_file)
    write_gemma_covar(df, vars, gemma_file)
    output_prefix <- paste0(nm, "_", tag)
    manifest <- rbind(manifest, data.frame(
      model = nm,
      subset = subset_label,
      phenotype_n = specs[[nm]]$pheno_n,
      covariate_file = gemma_file,
      output_prefix = output_prefix,
      stringsAsFactors = FALSE
    ))

    outcome_label <- if (specs[[nm]]$pheno_n == 1) "skincarotenoid" else if (specs[[nm]]$pheno_n == 2) "log2_plasma" else "discordance"
    covar_label <- paste(vars, collapse = " + ")
    plan <- rbind(plan, data.frame(
      model = nm,
      subset = subset_label,
      outcome = outcome_label,
      covariates = covar_label,
      rationale = specs[[nm]]$rationale,
      stringsAsFactors = FALSE
    ))
  }

  write.table(manifest, file = file.path(outdir, paste0("manifest_", subset_label, "_", tag, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  plan
}

plan_all <- rbind(
  write_manifest_set(core207, core207_specs, base_pc3, "pc3", "core207", outdir),
  write_manifest_set(core207, core207_specs, base_pc6, "pc6", "core207", outdir),
  write_manifest_set(full203, full203_specs, base_pc3, "pc3", "full203", outdir),
  write_manifest_set(full203, full203_specs, base_pc6, "pc6", "full203", outdir)
)
write.table(plan_all, file = file.path(outdir, "model_plan_with_rationale.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

cat("Finished writing GEMMA support files to", outdir, "\n")
cat("ID match mode:", match_mode, "\n")
cat("Matched genotype rows:", nrow(fam_sub), "\n")
cat("Core 207 subset:", nrow(core207), "\n")
cat("Full comparable 203 subset:", nrow(full203), "\n")
