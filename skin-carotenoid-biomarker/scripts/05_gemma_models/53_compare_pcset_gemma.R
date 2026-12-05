## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
#!/usr/bin/env Rscript

# Compare GEMMA PC-set test outputs (e.g., PC3 vs PC6)
# Produces:
#  - summary table with lambdaGC, min p, hit counts
#  - side-by-side QQ plots
#  - side-by-side Manhattan plots
#  - top-hit comparison table
# Optional:
#  - MDS scatterplots if metadata CSV is provided and contains C1-C6

args <- commandArgs(trailingOnly = TRUE)
run_dir   <- ifelse(length(args) >= 1, args[1], ".")
prefix1   <- ifelse(length(args) >= 2, args[2], "skin_base_core207_pc3")
prefix2   <- ifelse(length(args) >= 3, args[3], "skin_base_core207_pc6")
pcol      <- ifelse(length(args) >= 4, args[4], "p_wald")
outdir    <- ifelse(length(args) >= 5, args[5], file.path(run_dir, "plots_pcset_compare"))
label1    <- ifelse(length(args) >= 6, args[6], "PC3")
label2    <- ifelse(length(args) >= 7, args[7], "PC6")
meta_csv  <- ifelse(length(args) >= 8, args[8], "")

suppressWarnings({
  has_qqman <- requireNamespace("qqman", quietly = TRUE)
  has_ggplot2 <- requireNamespace("ggplot2", quietly = TRUE)
})

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "pdf"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "png"), recursive = TRUE, showWarnings = FALSE)

find_assoc <- function(run_dir, prefix) {
  cand <- c(
    file.path(run_dir, "output", paste0(prefix, ".assoc.txt")),
    file.path(run_dir, paste0(prefix, ".assoc.txt")),
    file.path(run_dir, "output", paste0(prefix, ".lmm.assoc.txt")),
    file.path(run_dir, paste0(prefix, ".lmm.assoc.txt"))
  )
  hit <- cand[file.exists(cand)]
  if (length(hit) == 0) stop("Association file not found for prefix: ", prefix)
  hit[1]
}

open_pdf <- function(file, width_in = 7, height_in = 7) {
  if ("cairo_pdf" %in% ls(getNamespace("grDevices"))) {
    grDevices::cairo_pdf(filename = file, width = width_in, height = height_in, family = "Helvetica")
  } else {
    grDevices::pdf(file = file, width = width_in, height = height_in, family = "Helvetica")
  }
}

standardize_assoc <- function(df, pcol) {
  cn <- names(df)
  # GEMMA columns are typically: chr, rs, ps, n_miss, allele1, allele0, af, beta, se, l_mle, p_wald, p_lrt, p_score
  chr_col <- if ("chr" %in% cn) "chr" else if ("CHR" %in% cn) "CHR" else stop("Missing chr column")
  bp_col  <- if ("ps" %in% cn) "ps" else if ("BP" %in% cn) "BP" else stop("Missing position column")
  snp_col <- if ("rs" %in% cn) "rs" else if ("SNP" %in% cn) "SNP" else stop("Missing SNP column")
  if (!(pcol %in% cn)) stop("Missing p-value column: ", pcol)

  out <- data.frame(
    CHR = suppressWarnings(as.numeric(df[[chr_col]])),
    BP  = suppressWarnings(as.numeric(df[[bp_col]])),
    SNP = as.character(df[[snp_col]]),
    P   = suppressWarnings(as.numeric(df[[pcol]])),
    stringsAsFactors = FALSE
  )

  if ("beta" %in% cn) out$beta <- suppressWarnings(as.numeric(df$beta))
  if ("se" %in% cn) out$se <- suppressWarnings(as.numeric(df$se))

  out <- out[is.finite(out$CHR) & is.finite(out$BP) & is.finite(out$P) & out$P > 0 & !is.na(out$SNP), , drop = FALSE]
  out <- out[order(out$CHR, out$BP), , drop = FALSE]
  rownames(out) <- NULL
  out
}

lambda_gc <- function(p) {
  p <- p[is.finite(p) & p > 0 & p <= 1]
  if (length(p) == 0) return(NA_real_)
  chisq <- stats::qchisq(pmax(p, .Machine$double.xmin), df = 1, lower.tail = FALSE)
  stats::median(chisq, na.rm = TRUE) / stats::qchisq(0.5, df = 1)
}

qq_dat <- function(p) {
  p <- p[is.finite(p) & p > 0 & p <= 1]
  p <- sort(p)
  n <- length(p)
  data.frame(
    exp = -log10(stats::ppoints(n)),
    obs = -log10(p)
  )
}

plot_qq_base <- function(p, main) {
  qd <- qq_dat(p)
  xmax <- max(qd$exp, na.rm = TRUE)
  ymax <- max(qd$obs, na.rm = TRUE)
  lim <- max(xmax, ymax)
  plot(qd$exp, qd$obs, pch = 20, cex = 0.5,
       xlab = expression(Expected~~-log[10](italic(p))),
       ylab = expression(Observed~~-log[10](italic(p))),
       main = main,
       xlim = c(0, lim), ylim = c(0, lim))
  abline(0, 1, col = "red", lty = 2)
}

plot_manhattan_base <- function(df, main, ylim_max = NULL) {
  if (!is.null(ylim_max) && is.finite(ylim_max)) {
    ylimit <- c(0, ylim_max)
  } else {
    ylimit <- c(0, max(10, ceiling(max(-log10(df$P), na.rm = TRUE))))
  }
  if (has_qqman) {
    qqman::manhattan(df, col = c("steelblue4", "orange3"), logp = TRUE, annotateTop = FALSE,
                     genomewideline = -log10(5e-8), suggestiveline = -log10(1e-6),
                     ylim = ylimit, main = main)
  } else {
    # Simple fallback Manhattan
    ord <- order(df$CHR, df$BP)
    df <- df[ord, , drop = FALSE]
    logp <- -log10(df$P)
    chr_levels <- sort(unique(df$CHR))
    cum_pos <- numeric(nrow(df))
    ticks <- numeric(length(chr_levels))
    offset <- 0
    for (i in seq_along(chr_levels)) {
      idx <- which(df$CHR == chr_levels[i])
      cum_pos[idx] <- df$BP[idx] + offset
      ticks[i] <- mean(range(cum_pos[idx]))
      offset <- max(cum_pos[idx])
    }
    cols <- rep(c("steelblue4", "orange3"), length.out = length(chr_levels))
    plot(cum_pos, logp, pch = 20, cex = 0.35,
         col = cols[match(df$CHR, chr_levels)], xaxt = "n",
         xlab = "Chromosome", ylab = expression(-log[10](italic(p))),
         main = main, ylim = ylimit)
    axis(1, at = ticks, labels = chr_levels, las = 2, cex.axis = 0.8)
    abline(h = -log10(5e-8), col = "red", lty = 2)
    abline(h = -log10(1e-6), col = "blue", lty = 3)
  }
}

summarize_assoc <- function(df, label) {
  data.frame(
    model = label,
    n_snps = nrow(df),
    lambda_gc = lambda_gc(df$P),
    min_p = min(df$P, na.rm = TRUE),
    n_p_lt_1e_5 = sum(df$P < 1e-5, na.rm = TRUE),
    n_p_lt_1e_6 = sum(df$P < 1e-6, na.rm = TRUE),
    n_p_lt_5e_8 = sum(df$P < 5e-8, na.rm = TRUE),
    top_snp = df$SNP[which.min(df$P)],
    top_chr = df$CHR[which.min(df$P)],
    top_bp = df$BP[which.min(df$P)],
    stringsAsFactors = FALSE
  )
}

read_and_prepare <- function(prefix) {
  path <- find_assoc(run_dir, prefix)
  df <- utils::read.table(path, header = TRUE, stringsAsFactors = FALSE)
  std <- standardize_assoc(df, pcol = pcol)
  attr(std, "path") <- path
  std
}

d1 <- read_and_prepare(prefix1)
d2 <- read_and_prepare(prefix2)

s1 <- summarize_assoc(d1, label1)
s2 <- summarize_assoc(d2, label2)
summary_tab <- rbind(s1, s2)
summary_tab$assoc_file <- c(attr(d1, "path"), attr(d2, "path"))
summary_tab$decision_hint <- c("", "")

# Add a simple recommendation column
lambda1 <- s1$lambda_gc
lambda2 <- s2$lambda_gc
same_hits <- identical(s1$top_snp, s2$top_snp)
if (is.finite(lambda1) && is.finite(lambda2)) {
  summary_tab$decision_hint[1] <- if (lambda1 <= lambda2 + 0.01) "Prefer smaller PC set unless QQ/top loci clearly worse" else "Check inflation"
  summary_tab$decision_hint[2] <- if (lambda2 + 0.01 < lambda1) "Use larger PC set only if QQ/lambda clearly improved" else "Probably unnecessary extra PCs"
}

utils::write.table(summary_tab,
                   file = file.path(outdir, "tables", paste0("pcset_compare_summary_", pcol, ".tsv")),
                   sep = "\t", quote = FALSE, row.names = FALSE)

# Top hits and overlap
get_top <- function(df, label, n = 20) {
  out <- df[order(df$P), , drop = FALSE]
  out <- head(out, n)
  out$model <- label
  out
}

top1 <- get_top(d1, label1, n = 20)
top2 <- get_top(d2, label2, n = 20)
utils::write.table(rbind(top1, top2),
                   file = file.path(outdir, "tables", paste0("pcset_top20_", pcol, ".tsv")),
                   sep = "\t", quote = FALSE, row.names = FALSE)

# Union of top SNPs from both models
union_snps <- unique(c(top1$SNP, top2$SNP))
join1 <- d1[match(union_snps, d1$SNP), c("SNP", "CHR", "BP", "P")]
join2 <- d2[match(union_snps, d2$SNP), c("SNP", "P")]
colnames(join1)[4] <- paste0("P_", label1)
colnames(join2)[2] <- paste0("P_", label2)
lead_compare <- merge(join1, join2, by = "SNP", all = TRUE)
utils::write.table(lead_compare,
                   file = file.path(outdir, "tables", paste0("pcset_lead_compare_", pcol, ".tsv")),
                   sep = "\t", quote = FALSE, row.names = FALSE)

# QQ side-by-side
qq_pdf <- file.path(outdir, "pdf", paste0("pcset_qq_compare_", pcol, ".pdf"))
open_pdf(qq_pdf, width_in = 11, height_in = 5.5)
par(mfrow = c(1, 2), mar = c(5.1, 5.1, 4.1, 1.1))
plot_qq_base(d1$P, paste0(label1, " QQ\n", prefix1, "\nlambda=", sprintf("%.3f", s1$lambda_gc)))
plot_qq_base(d2$P, paste0(label2, " QQ\n", prefix2, "\nlambda=", sprintf("%.3f", s2$lambda_gc)))
dev.off()

png(file.path(outdir, "png", paste0("pcset_qq_compare_", pcol, ".png")), width = 2200, height = 1100, res = 200)
par(mfrow = c(1, 2), mar = c(5.1, 5.1, 4.1, 1.1))
plot_qq_base(d1$P, paste0(label1, " QQ\n", prefix1, "\nlambda=", sprintf("%.3f", s1$lambda_gc)))
plot_qq_base(d2$P, paste0(label2, " QQ\n", prefix2, "\nlambda=", sprintf("%.3f", s2$lambda_gc)))
dev.off()

# Manhattan side-by-side with shared y limit
shared_ylim <- max(10, ceiling(max(c(-log10(d1$P), -log10(d2$P)), na.rm = TRUE)))
man_pdf <- file.path(outdir, "pdf", paste0("pcset_manhattan_compare_", pcol, ".pdf"))
open_pdf(man_pdf, width_in = 14, height_in = 5.5)
par(mfrow = c(1, 2), mar = c(5.1, 4.6, 4.1, 1.1))
plot_manhattan_base(d1, paste0(label1, " Manhattan\n", prefix1), ylim_max = shared_ylim)
plot_manhattan_base(d2, paste0(label2, " Manhattan\n", prefix2), ylim_max = shared_ylim)
dev.off()

png(file.path(outdir, "png", paste0("pcset_manhattan_compare_", pcol, ".png")), width = 2800, height = 1100, res = 200)
par(mfrow = c(1, 2), mar = c(5.1, 4.6, 4.1, 1.1))
plot_manhattan_base(d1, paste0(label1, " Manhattan\n", prefix1), ylim_max = shared_ylim)
plot_manhattan_base(d2, paste0(label2, " Manhattan\n", prefix2), ylim_max = shared_ylim)
dev.off()

# Lambda barplot
lambda_pdf <- file.path(outdir, "pdf", paste0("pcset_lambda_compare_", pcol, ".pdf"))
open_pdf(lambda_pdf, width_in = 6, height_in = 5)
vals <- c(s1$lambda_gc, s2$lambda_gc)
barplot(vals, names.arg = c(label1, label2), ylim = c(0, max(1.1, vals, na.rm = TRUE) * 1.1),
        ylab = expression(lambda[GC]), main = paste0("Genomic inflation comparison (", pcol, ")"))
abline(h = 1, col = "red", lty = 2)
dev.off()

png(file.path(outdir, "png", paste0("pcset_lambda_compare_", pcol, ".png")), width = 1200, height = 1000, res = 200)
barplot(vals, names.arg = c(label1, label2), ylim = c(0, max(1.1, vals, na.rm = TRUE) * 1.1),
        ylab = expression(lambda[GC]), main = paste0("Genomic inflation comparison (", pcol, ")"))
abline(h = 1, col = "red", lty = 2)
dev.off()

# Optional metadata visualizations: C1-C6 by race/site if provided
if (nzchar(meta_csv) && file.exists(meta_csv)) {
  meta <- tryCatch(utils::read.csv(meta_csv, stringsAsFactors = FALSE, check.names = FALSE), error = function(e) NULL)
  if (!is.null(meta)) {
    needed <- c("C1", "C2", "C3", "C4", "C5", "C6")
    if (all(needed %in% names(meta))) {
      race_col <- if ("race_ethn" %in% names(meta)) "race_ethn" else NA
      site_col <- if ("site" %in% names(meta)) "site" else NA

      # Base scatter with race if available, else site, else plain points
      scatter_col <- NULL
      scatter_lbl <- NULL
      if (!is.na(race_col)) {
        scatter_col <- as.factor(meta[[race_col]])
        scatter_lbl <- race_col
      } else if (!is.na(site_col)) {
        scatter_col <- as.factor(meta[[site_col]])
        scatter_lbl <- site_col
      }

      plot_scatter <- function(x, y, xlab, ylab, main) {
        if (!is.null(scatter_col)) {
          cols <- as.integer(scatter_col)
          plot(meta[[x]], meta[[y]], col = cols, pch = 19, cex = 0.7, xlab = xlab, ylab = ylab, main = main)
          legend("topright", legend = levels(scatter_col), col = seq_along(levels(scatter_col)), pch = 19, cex = 0.7, bty = "n", title = scatter_lbl)
        } else {
          plot(meta[[x]], meta[[y]], pch = 19, cex = 0.7, xlab = xlab, ylab = ylab, main = main)
        }
      }

      open_pdf(file.path(outdir, "pdf", "pcset_mds_scatter.pdf"), width_in = 10, height_in = 10)
      par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3.5, 1.5))
      plot_scatter("C1", "C2", "C1", "C2", "Major ancestry structure")
      plot_scatter("C2", "C3", "C2", "C3", "Add C3")
      plot_scatter("C3", "C4", "C3", "C4", "Do higher PCs show structure?")
      plot_scatter("C4", "C5", "C4", "C5", "Residual structure")
      dev.off()

      png(file.path(outdir, "png", "pcset_mds_scatter.png"), width = 2000, height = 2000, res = 200)
      par(mfrow = c(2, 2), mar = c(4.5, 4.5, 3.5, 1.5))
      plot_scatter("C1", "C2", "C1", "C2", "Major ancestry structure")
      plot_scatter("C2", "C3", "C2", "C3", "Add C3")
      plot_scatter("C3", "C4", "C3", "C4", "Do higher PCs show structure?")
      plot_scatter("C4", "C5", "C4", "C5", "Residual structure")
      dev.off()
    }
  }
}

message("Wrote PC-set comparison outputs to: ", outdir)
