## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
#!/usr/bin/env Rscript

args <- commandArgs(trailingOnly = TRUE)

# Usage:
# Rscript 52_plot_gemma_all_models.R [RUN_DIR] [SUPDIR] [PCSET] [SCOPE] [TESTS] [OUT_SUBDIR]
#
# RUN_DIR   : directory containing GEMMA run outputs (expects RUN_DIR/output/*.assoc.txt)
# SUPDIR    : directory with manifest_*.tsv files from the generator: 50_generate_gemma_inputs_from_meta
# PCSET     : pc3 or pc6; only used when scope is core207/full203/all
# SCOPE     : all, core207, full203, or scan
#             scan = ignore manifests and plot every *.assoc.txt in RUN_DIR/output
# TESTS     : p_wald, p_lrt, p_score, all, or comma-separated list
# OUT_SUBDIR: subdirectory created under RUN_DIR for plots and tables
#
# Examples:
# 1) Plot all comparable full203 models after the main run
# Rscript 52_plot_gemma_all_models.R \
#   $PROJECT_DIR/Imputation/skin_models_gemma \
#   $PROJECT_DIR/Imputation/supporting_files/skin_models_gemma \
#   pc3 full203 p_wald plots_pc3_full203
#
# 2) Plot the PC-set test directory without a manifest
# Rscript 52_plot_gemma_all_models.R \
#   $PROJECT_DIR/Imputation/gemma_pcset_test_v3 \
#   NA NA scan p_wald plots_scan

run_dir  <- if (length(args) >= 1) args[1] else paste0(PROJECT_DIR, "/Imputation/skin_models_gemma")
supdir   <- if (length(args) >= 2) args[2] else paste0(PROJECT_DIR, "/Imputation/supporting_files/skin_models_gemma")
pcset    <- if (length(args) >= 3) args[3] else "pc3"
scope    <- if (length(args) >= 4) args[4] else "all"
p_tests_arg <- if (length(args) >= 5) args[5] else "p_wald"
out_subdir <- if (length(args) >= 6) args[6] else paste0("plots_", ifelse(scope == "scan", "scan", paste0(pcset, "_", scope)))

suppressPackageStartupMessages({
  if (!requireNamespace("qqman", quietly = TRUE)) {
    stop("Package 'qqman' is required. Install with install.packages('qqman').")
  }
})
library(qqman)

safe_dir_create <- function(path) dir.create(path, recursive = TRUE, showWarnings = FALSE)
open_pdf <- function(file, width_in = 8, height_in = 5) {
  if ("cairo_pdf" %in% ls(getNamespace("grDevices"))) {
    grDevices::cairo_pdf(filename = file, width = width_in, height = height_in, family = "Helvetica")
  } else {
    grDevices::pdf(file = file, width = width_in, height = height_in, family = "Helvetica")
  }
}

split_tests <- function(x) {
  if (tolower(x) == "all") return(c("p_wald", "p_lrt", "p_score"))
  out <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  out <- out[nzchar(out)]
  valid <- c("p_wald", "p_lrt", "p_score")
  bad <- setdiff(out, valid)
  if (length(bad) > 0) stop("Unknown test(s): ", paste(bad, collapse = ", "))
  unique(out)
}

p_tests <- split_tests(p_tests_arg)

out_dir <- file.path(run_dir, out_subdir)
safe_dir_create(out_dir)
safe_dir_create(file.path(out_dir, "manhattan_pdf"))
safe_dir_create(file.path(out_dir, "qq_pdf"))
safe_dir_create(file.path(out_dir, "manhattan_png"))
safe_dir_create(file.path(out_dir, "qq_png"))
safe_dir_create(file.path(out_dir, "tables"))

read_manifest <- function(f) read.delim(f, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)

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
    stop("scope must be one of: all, core207, full203, scan")
  )
  missing_manifest <- manifest_files[!file.exists(manifest_files)]
  if (length(missing_manifest) > 0) stop("Missing manifest file(s): ", paste(missing_manifest, collapse = ", "))
  manifest <- do.call(rbind, lapply(manifest_files, read_manifest))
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

chr_to_numeric <- function(x) {
  x <- as.character(x)
  x <- gsub("^chr", "", x, ignore.case = TRUE)
  x[x %in% c("X", "x")] <- "23"
  x[x %in% c("Y", "y")] <- "24"
  x[x %in% c("XY", "xy")] <- "25"
  x[x %in% c("MT", "Mt", "mt", "M", "m")] <- "26"
  suppressWarnings(as.numeric(x))
}

calc_lambda <- function(p) {
  p <- p[is.finite(p) & !is.na(p) & p > 0 & p <= 1]
  if (length(p) == 0) return(NA_real_)
  chisq <- qchisq(p, df = 1, lower.tail = FALSE)
  median(chisq, na.rm = TRUE) / qchisq(0.5, df = 1)
}

pretty_test <- function(x) {
  switch(x, p_wald = "Wald", p_lrt = "LRT", p_score = "Score", x)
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

colorz <- c("hotpink", "yellow", "firebrick2", "lawngreen", "sienna1", "cadetblue2",
            "gold", "mediumpurple1", "chartreuse4", "lightpink", "blue", "orange", "purple3")

summary_rows <- list()
lead_rows <- list()
missing_assoc <- character(0)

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

  dat <- tryCatch(
    read.table(assoc_file, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) NULL
  )
  if (is.null(dat) || nrow(dat) == 0) {
    missing_assoc <- c(missing_assoc, row$output_prefix)
    next
  }

  required_cols <- c("chr", "rs", "ps")
  if (!all(required_cols %in% colnames(dat))) {
    warning("Skipping ", assoc_file, " because required columns are missing: ",
            paste(setdiff(required_cols, colnames(dat)), collapse = ", "))
    next
  }

  dat$CHR <- chr_to_numeric(dat$chr)
  dat$BP  <- suppressWarnings(as.numeric(dat$ps))
  dat$SNP <- as.character(dat$rs)

  subset_label <- if ("subset" %in% colnames(row)) row$subset else NA_character_
  phenotype_n <- if ("phenotype_n" %in% colnames(row)) row$phenotype_n else NA_integer_
  outcome_label <- infer_outcome(phenotype_n, prefix = row$output_prefix)

  base_meta <- data.frame(
    model = if ("model" %in% colnames(row)) row$model else row$output_prefix,
    subset = subset_label,
    phenotype_n = phenotype_n,
    outcome = outcome_label,
    output_prefix = row$output_prefix,
    assoc_file = assoc_file,
    n_snps_total = nrow(dat),
    stringsAsFactors = FALSE
  )

  for (ptest in p_tests) {
    if (!(ptest %in% colnames(dat))) next

    p <- suppressWarnings(as.numeric(dat[[ptest]]))
    keep <- is.finite(dat$CHR) & is.finite(dat$BP) & !is.na(dat$SNP) & is.finite(p) & !is.na(p) & p > 0 & p <= 1
    dd <- dat[keep, c("CHR", "BP", "SNP"), drop = FALSE]
    dd$P <- p[keep]
    if (nrow(dd) == 0) next

    lambda <- calc_lambda(dd$P)
    n_gws  <- sum(dd$P < 5e-8, na.rm = TRUE)
    n_sugg <- sum(dd$P < 1e-6, na.rm = TRUE)
    min_p  <- min(dd$P, na.rm = TRUE)
    max_logp <- max(-log10(dd$P), na.rm = TRUE)

    summary_rows[[length(summary_rows) + 1]] <- data.frame(
      base_meta,
      test = ptest,
      lambda_gc = lambda,
      n_snps_plotted = nrow(dd),
      n_genomewide = n_gws,
      n_suggestive = n_sugg,
      min_p = min_p,
      top_log10p = max_logp,
      stringsAsFactors = FALSE
    )

    top_idx <- order(dd$P, decreasing = FALSE)[seq_len(min(20, nrow(dd)))]
    lead <- dd[top_idx, , drop = FALSE]
    lead_rows[[length(lead_rows) + 1]] <- data.frame(
      model = if ("model" %in% colnames(row)) row$model else row$output_prefix,
      subset = subset_label,
      phenotype_n = phenotype_n,
      outcome = outcome_label,
      output_prefix = row$output_prefix,
      test = ptest,
      rank = seq_len(nrow(lead)),
      lead,
      minus_log10_p = -log10(lead$P),
      stringsAsFactors = FALSE
    )

    title_stub <- paste0(row$output_prefix, " | ", pretty_test(ptest))
    safe_stub  <- gsub("[^A-Za-z0-9_.-]+", "_", paste0(row$output_prefix, "_", ptest))
    y_upper <- max(10, ceiling(max_logp + 1))

    open_pdf(file.path(out_dir, "manhattan_pdf", paste0("manhattan_", safe_stub, ".pdf")), 10, 4.8)
    par(mar = c(4.8, 4.8, 3.5, 1.2))
    qqman::manhattan(
      dd,
      col = colorz,
      logp = TRUE,
      annotateTop = FALSE,
      genomewideline = -log10(5e-8),
      suggestiveline = -log10(1e-6),
      ylim = c(0, y_upper),
      cex = 0.55,
      cex.axis = 1,
      cex.lab = 1,
      main = title_stub
    )
    mtext(side = 3, line = 0.2,
          text = paste0("lambdaGC=", formatC(lambda, digits = 3, format = "f"),
                        "; GWS=", n_gws, "; Suggestive=", n_sugg), cex = 0.85)
    dev.off()

    png(filename = file.path(out_dir, "manhattan_png", paste0("manhattan_", safe_stub, ".png")),
        width = 1800, height = 850, res = 180)
    par(mar = c(4.8, 4.8, 3.5, 1.2))
    qqman::manhattan(
      dd,
      col = colorz,
      logp = TRUE,
      annotateTop = FALSE,
      genomewideline = -log10(5e-8),
      suggestiveline = -log10(1e-6),
      ylim = c(0, y_upper),
      cex = 0.55,
      cex.axis = 1,
      cex.lab = 1,
      main = title_stub
    )
    mtext(side = 3, line = 0.2,
          text = paste0("lambdaGC=", formatC(lambda, digits = 3, format = "f"),
                        "; GWS=", n_gws, "; Suggestive=", n_sugg), cex = 0.85)
    dev.off()

    open_pdf(file.path(out_dir, "qq_pdf", paste0("qq_", safe_stub, ".pdf")), 6, 6)
    par(mar = c(5, 5, 3.5, 1.2))
    qqman::qq(dd$P, main = title_stub)
    mtext(side = 3, line = 0.2,
          text = paste0("lambdaGC=", formatC(lambda, digits = 3, format = "f"),
                        "; minP=", format(min_p, scientific = TRUE, digits = 3)), cex = 0.85)
    dev.off()

    png(filename = file.path(out_dir, "qq_png", paste0("qq_", safe_stub, ".png")),
        width = 1100, height = 1100, res = 180)
    par(mar = c(5, 5, 3.5, 1.2))
    qqman::qq(dd$P, main = title_stub)
    mtext(side = 3, line = 0.2,
          text = paste0("lambdaGC=", formatC(lambda, digits = 3, format = "f"),
                        "; minP=", format(min_p, scientific = TRUE, digits = 3)), cex = 0.85)
    dev.off()
  }
}

summary_df <- if (length(summary_rows) > 0) do.call(rbind, summary_rows) else data.frame()
lead_df    <- if (length(lead_rows) > 0) do.call(rbind, lead_rows) else data.frame()

if (nrow(summary_df) > 0) {
  summary_df <- summary_df[order(summary_df$output_prefix, summary_df$test), , drop = FALSE]
  write.table(summary_df,
              file = file.path(out_dir, "tables", paste0("gemma_plot_summary_", ifelse(scope == "scan", "scan", pcset), "_", scope, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

if (nrow(lead_df) > 0) {
  write.table(lead_df,
              file = file.path(out_dir, "tables", paste0("gemma_top20_hits_", ifelse(scope == "scan", "scan", pcset), "_", scope, ".tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  gws <- lead_df[lead_df$P < 5e-8, , drop = FALSE]
  if (nrow(gws) > 0) {
    write.table(gws,
                file = file.path(out_dir, "tables", paste0("gemma_genomewide_hits_", ifelse(scope == "scan", "scan", pcset), "_", scope, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  }
}

if (length(missing_assoc) > 0) {
  writeLines(unique(missing_assoc), con = file.path(out_dir, "tables", paste0("missing_assoc_prefixes_", ifelse(scope == "scan", "scan", pcset), "_", scope, ".txt")))
}

cat("Finished plotting GEMMA results.\n")
cat("run_dir: ", run_dir, "\n", sep = "")
cat("scope:   ", scope, "\n", sep = "")
cat("pcset:   ", pcset, "\n", sep = "")
cat("tests:   ", paste(p_tests, collapse = ", "), "\n", sep = "")
cat("out_dir: ", out_dir, "\n", sep = "")
if (length(missing_assoc) > 0) {
  cat("Missing association files for ", length(unique(missing_assoc)), " prefix(es). See missing_assoc_prefixes file.\n", sep = "")
}
