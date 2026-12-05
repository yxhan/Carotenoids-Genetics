## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

# Usage:
# Rscript 55_consolidate_gemma_results.R [RUN_DIR] [SUPDIR] [PCSET] [SCOPE] [OUT_SUBDIR]
#
# RUN_DIR   : directory containing GEMMA outputs (expects RUN_DIR/output/*.assoc.txt)
# SUPDIR    : directory containing manifest_*.tsv files
# PCSET     : pc3 or pc6 (ignored if SCOPE=scan)
# SCOPE     : core207, full203, all, or scan
# OUT_SUBDIR: subdirectory created under RUN_DIR for consolidated outputs

run_dir <- if (length(args) >= 1) args[1] else paste0(PROJECT_DIR, "/Imputation/skin_models_gemma")
supdir  <- if (length(args) >= 2) args[2] else paste0(PROJECT_DIR, "/supporting_files/skin_models_gemma")
pcset   <- if (length(args) >= 3) args[3] else "pc3"
scope   <- if (length(args) >= 4) args[4] else "full203"
out_subdir <- if (length(args) >= 5) args[5] else paste0("postgwas_consolidated_", ifelse(scope == "scan", "scan", paste0(pcset, "_", scope)))

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Package 'data.table' is required. Install with install.packages('data.table').")
  }
})
library(data.table)

safe_dir_create <- function(path) dir.create(path, recursive = TRUE, showWarnings = FALSE)
out_dir <- file.path(run_dir, out_subdir)
safe_dir_create(out_dir)
safe_dir_create(file.path(out_dir, "tables"))

read_manifest <- function(f) fread(f, sep = "\t", header = TRUE, data.table = FALSE)

build_manifest_from_scan <- function(run_dir) {
  outdir <- file.path(run_dir, "output")
  files <- c(
    list.files(outdir, pattern = "\\.assoc\\.txt$", full.names = TRUE),
    list.files(outdir, pattern = "\\.lmm\\.assoc\\.txt$", full.names = TRUE),
    list.files(run_dir, pattern = "\\.assoc\\.txt$", full.names = TRUE),
    list.files(run_dir, pattern = "\\.lmm\\.assoc\\.txt$", full.names = TRUE)
  )
  files <- sort(unique(files[file.exists(files)]))
  if (length(files) == 0) stop("No association files found under ", run_dir)

  prefix_from_file <- function(x) {
    bn <- basename(x)
    bn <- sub("\\.lmm\\.assoc\\.txt$", "", bn)
    bn <- sub("\\.assoc\\.txt$", "", bn)
    bn
  }

  data.frame(
    model = prefix_from_file(files),
    subset = NA_character_,
    phenotype_n = NA_integer_,
    covariate_file = NA_character_,
    output_prefix = prefix_from_file(files),
    assoc_file_override = files,
    stringsAsFactors = FALSE
  )
}

if (scope == "scan") {
  manifest <- build_manifest_from_scan(run_dir)
} else {
  manifest_files <- switch(
    scope,
    "core207" = file.path(supdir, paste0("manifest_core207_", pcset, ".tsv")),
    "full203" = file.path(supdir, paste0("manifest_full203_", pcset, ".tsv")),
    "all" = c(
      file.path(supdir, paste0("manifest_core207_", pcset, ".tsv")),
      file.path(supdir, paste0("manifest_full203_", pcset, ".tsv"))
    ),
    stop("scope must be one of: core207, full203, all, scan")
  )
  missing_manifest <- manifest_files[!file.exists(manifest_files)]
  if (length(missing_manifest) > 0) stop("Missing manifest file(s): ", paste(missing_manifest, collapse = ", "))
  manifest <- rbindlist(lapply(manifest_files, read_manifest), fill = TRUE)
}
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

infer_outcome <- function(n, prefix = NULL) {
  if (is.na(n)) {
    if (!is.null(prefix)) return(prefix)
    return("unknown")
  }
  n <- as.integer(n)
  if (n == 1) return("Skin")
  if (n == 2) return("log2(Plasma)")
  if (n == 3) return("Discordance")
  paste0("phenotype_n_", n)
}

calc_lambda <- function(p) {
  p <- p[is.finite(p) & !is.na(p) & p > 0 & p <= 1]
  if (length(p) == 0) return(NA_real_)
  chisq <- qchisq(p, df = 1, lower.tail = FALSE)
  median(chisq, na.rm = TRUE) / qchisq(0.5, df = 1)
}

full_tsv <- file.path(out_dir, paste0("gemma_all_models_", ifelse(scope == "scan", "scan", paste0(pcset, "_", scope)), ".tsv"))
if (file.exists(full_tsv)) file.remove(full_tsv)
if (file.exists(paste0(full_tsv, ".gz"))) file.remove(paste0(full_tsv, ".gz"))

summary_rows <- list()
missing_assoc <- character(0)
first_write <- TRUE

wanted_cols <- c("chr", "rs", "ps", "n_miss", "allele1", "allele0", "af", "beta", "se", "p_wald", "p_lrt", "p_score")

for (i in seq_len(nrow(manifest))) {
  row <- manifest[i, , drop = FALSE]
  assoc_file <- if ("assoc_file_override" %in% colnames(row) && !is.na(row$assoc_file_override)) {
    row$assoc_file_override
  } else {
    assoc_path_for_prefix(row$output_prefix)
  }

  if (is.na(assoc_file) || !file.exists(assoc_file)) {
    missing_assoc <- c(missing_assoc, row$output_prefix)
    next
  }

  hdr <- names(fread(assoc_file, nrows = 0, showProgress = FALSE))
  keep <- intersect(wanted_cols, hdr)
  if (!all(c("chr", "rs", "ps") %in% keep)) {
    warning("Skipping ", assoc_file, " because chr/rs/ps columns were not all present.")
    next
  }

  dt <- fread(assoc_file, select = keep, showProgress = FALSE)
  dt[, output_prefix := row$output_prefix]
  dt[, model := if ("model" %in% colnames(row)) row$model else row$output_prefix]
  dt[, subset := if ("subset" %in% colnames(row)) row$subset else NA_character_]
  dt[, phenotype_n := if ("phenotype_n" %in% colnames(row)) row$phenotype_n else NA_integer_]
  dt[, outcome := infer_outcome(if ("phenotype_n" %in% colnames(row)) row$phenotype_n else NA_integer_, row$output_prefix)]

  setcolorder(dt, c("output_prefix", "model", "subset", "phenotype_n", "outcome", setdiff(names(dt), c("output_prefix", "model", "subset", "phenotype_n", "outcome"))))
  fwrite(dt, full_tsv, sep = "\t", append = !first_write, col.names = first_write)
  first_write <- FALSE

  for (ptest in intersect(c("p_wald", "p_lrt", "p_score"), names(dt))) {
    p <- suppressWarnings(as.numeric(dt[[ptest]]))
    p_ok <- p[is.finite(p) & !is.na(p) & p > 0 & p <= 1]
    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      output_prefix = row$output_prefix,
      model = if ("model" %in% colnames(row)) row$model else row$output_prefix,
      subset = if ("subset" %in% colnames(row)) row$subset else NA_character_,
      phenotype_n = if ("phenotype_n" %in% colnames(row)) row$phenotype_n else NA_integer_,
      outcome = infer_outcome(if ("phenotype_n" %in% colnames(row)) row$phenotype_n else NA_integer_, row$output_prefix),
      test = ptest,
      n_rows = nrow(dt),
      n_valid_p = length(p_ok),
      min_p = if (length(p_ok)) min(p_ok, na.rm = TRUE) else NA_real_,
      n_gws = if (length(p_ok)) sum(p_ok < 5e-8, na.rm = TRUE) else 0L,
      n_suggestive = if (length(p_ok)) sum(p_ok < 1e-6, na.rm = TRUE) else 0L,
      lambda_gc = if (length(p_ok)) calc_lambda(p_ok) else NA_real_,
      assoc_file = assoc_file,
      stringsAsFactors = FALSE
    )
  }
}

if (!file.exists(full_tsv)) stop("No association files were consolidated. Check RUN_DIR and manifest files.")

summary_dt <- rbindlist(summary_rows, fill = TRUE)
fwrite(summary_dt, file.path(out_dir, "tables", "gemma_model_summary.tsv"), sep = "\t")

best_dt <- summary_dt[order(test, min_p), .SD[1], by = test]
fwrite(best_dt, file.path(out_dir, "tables", "gemma_best_model_per_test.tsv"), sep = "\t")

writeLines(sort(unique(missing_assoc)), con = file.path(out_dir, "tables", "missing_assoc_prefixes.txt"))

system2("gzip", c("-f", full_tsv))

cat("Wrote consolidated association table to", paste0(full_tsv, ".gz"), "\n")
cat("Wrote model summaries under", file.path(out_dir, "tables"), "\n")
