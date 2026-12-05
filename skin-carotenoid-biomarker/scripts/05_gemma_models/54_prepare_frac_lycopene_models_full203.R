## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)
supdir <- if (length(args) >= 1) args[[1]] else paste0(PROJECT_DIR, "/supporting_files/skin_models_gemma")
pcset <- if (length(args) >= 2) args[[2]] else "pc3"

if (!pcset %in% c("pc3", "pc6")) {
  stop("PCSET must be 'pc3' or 'pc6'.")
}

message("[INFO] SUPDIR=", supdir)
message("[INFO] PCSET=", pcset)

read_tsv <- function(path) {
  if (!file.exists(path)) stop("File not found: ", path)
  read.delim(path, sep = "\t", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
}

write_support <- function(df, file) {
  write.table(df, file = file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

write_gemma_covar <- function(df, file) {
  covars <- df[, setdiff(colnames(df), c("FID", "IID")), drop = FALSE]
  gemma <- cbind(intercept = 1, covars)
  write.table(gemma, file = file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}

merge_frac <- function(base_df, frac_df) {
  key_base <- paste(base_df$FID, base_df$IID, sep = "\t")
  key_frac <- paste(frac_df$FID, frac_df$IID, sep = "\t")
  idx <- match(key_base, key_frac)
  if (anyNA(idx)) {
    missing <- key_base[is.na(idx)]
    stop("Missing frac_lycopene values for IDs: ", paste(missing, collapse = ", "))
  }
  out <- base_df
  out$frac_lycopene <- frac_df$frac_lycopene[idx]
  if (any(is.na(out$frac_lycopene))) {
    stop("frac_lycopene contains missing values in the full203 subset.")
  }
  out
}

base_support_file   <- file.path(supdir, sprintf("covar_skin_base_203_%s.support.tsv", pcset))
plasma_support_file <- file.path(supdir, sprintf("covar_skin_on_plasma_203_%s.support.tsv", pcset))
pheno_support_file  <- file.path(supdir, "phenotypes_full203.support.tsv")
manifest_file       <- file.path(supdir, sprintf("manifest_full203_%s.tsv", pcset))
plan_file           <- file.path(supdir, "model_plan_with_rationale.tsv")

base_support   <- read_tsv(base_support_file)
plasma_support <- read_tsv(plasma_support_file)
pheno_support  <- read_tsv(pheno_support_file)

required_pheno_cols <- c("FID", "IID", "frac_lycopene")
missing_cols <- setdiff(required_pheno_cols, colnames(pheno_support))
if (length(missing_cols) > 0) {
  stop("phenotypes_full203.support.tsv is missing required column(s): ", paste(missing_cols, collapse = ", "))
}

frac_only <- pheno_support[, required_pheno_cols, drop = FALSE]

skin_frac_support <- merge_frac(base_support, frac_only)
skin_plasma_frac_support <- merge_frac(plasma_support, frac_only)

skin_frac_support_file <- file.path(supdir, sprintf("covar_skin_frac_lycopene_203_%s.support.tsv", pcset))
skin_frac_gemma_file   <- file.path(supdir, sprintf("covar_skin_frac_lycopene_203_%s.gemma.txt", pcset))
skin_plasma_frac_support_file <- file.path(supdir, sprintf("covar_skin_plasma_frac_lycopene_203_%s.support.tsv", pcset))
skin_plasma_frac_gemma_file   <- file.path(supdir, sprintf("covar_skin_plasma_frac_lycopene_203_%s.gemma.txt", pcset))

write_support(skin_frac_support, skin_frac_support_file)
write_gemma_covar(skin_frac_support, skin_frac_gemma_file)
write_support(skin_plasma_frac_support, skin_plasma_frac_support_file)
write_gemma_covar(skin_plasma_frac_support, skin_plasma_frac_gemma_file)

mini_manifest <- data.frame(
  model = c("skin_frac_lycopene_203", "skin_plasma_frac_lycopene_203"),
  subset = c("full203", "full203"),
  phenotype_n = c(1L, 1L),
  covariate_file = c(skin_frac_gemma_file, skin_plasma_frac_gemma_file),
  output_prefix = c(sprintf("skin_frac_lycopene_203_%s", pcset), sprintf("skin_plasma_frac_lycopene_203_%s", pcset)),
  stringsAsFactors = FALSE
)
mini_manifest_file <- file.path(supdir, sprintf("manifest_full203_frac_lycopene_%s.tsv", pcset))
write.table(mini_manifest, file = mini_manifest_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

if (file.exists(manifest_file)) {
  manifest <- read_tsv(manifest_file)
  if (!file.exists(paste0(manifest_file, ".pre_frac_lycopene_backup"))) {
    file.copy(manifest_file, paste0(manifest_file, ".pre_frac_lycopene_backup"), overwrite = FALSE)
  }
  manifest2 <- rbind(manifest, mini_manifest)
  manifest2 <- manifest2[!duplicated(manifest2$output_prefix), , drop = FALSE]
  write.table(manifest2, file = manifest_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

plan_add <- data.frame(
  model = c("skin_frac_lycopene_203", "skin_plasma_frac_lycopene_203"),
  subset = c("full203", "full203"),
  outcome = c("skincarotenoid", "skincarotenoid"),
  covariates = c(
    paste(colnames(skin_frac_support)[!(colnames(skin_frac_support) %in% c("FID", "IID"))], collapse = " + "),
    paste(colnames(skin_plasma_frac_support)[!(colnames(skin_plasma_frac_support) %in% c("FID", "IID"))], collapse = " + ")
  ),
  rationale = c(
    "Composition-adjusted sensitivity model adding plasma lycopene fraction on the comparable 203-person ladder subset.",
    "Skin-specific composition-adjusted sensitivity model adding both log2 plasma carotenoids and plasma lycopene fraction on the comparable 203-person ladder subset."
  ),
  stringsAsFactors = FALSE
)
plan_add_file <- file.path(supdir, sprintf("model_plan_frac_lycopene_full203_%s.tsv", pcset))
write.table(plan_add, file = plan_add_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)

if (file.exists(plan_file)) {
  plan <- read_tsv(plan_file)
  if (!file.exists(paste0(plan_file, ".pre_frac_lycopene_backup"))) {
    file.copy(plan_file, paste0(plan_file, ".pre_frac_lycopene_backup"), overwrite = FALSE)
  }
  plan2 <- rbind(plan, plan_add)
  plan2 <- plan2[!duplicated(plan2$model), , drop = FALSE]
  write.table(plan2, file = plan_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

cat("Prepared full203 frac_lycopene files for", pcset, "\n")
cat("  ", skin_frac_gemma_file, "\n")
cat("  ", skin_plasma_frac_gemma_file, "\n")
cat("Mini manifest:\n  ", mini_manifest_file, "\n")
cat("Updated manifest (if present):\n  ", manifest_file, "\n")
