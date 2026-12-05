## --- portability preamble (added for public release; see config/config.R) ---
PROJECT_DIR <- Sys.getenv("PROJECT_DIR", unset = getwd())
CAROT_WORKDIR <- Sys.getenv("CAROT_WORKDIR", unset = PROJECT_DIR)
## --- end preamble ---
# merge 4 race_ethn frq files to a wide one and then plot by 16_plot_af.R
# generating scripts are 12_run_plot_association_imputation_race_ethn.sh and then select_var_from_assoc.R

setwd(CAROT_WORKDIR)
workdir = getwd()

list.files("./Imputation/plinkout/MIS_race/", pattern = "covar2_inflated_1e-7.txt", all.files = T)

files <- c(
  race_ethn1 = "./Imputation/plinkout/MIS_race/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn1.skincarotenoids_PLINK_covar2_inflated_1e-7.txt",
  race_ethn2 = "./Imputation/plinkout/MIS_race/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn2.skincarotenoids_PLINK_covar2_inflated_1e-7.txt",
  race_ethn3 = "./Imputation/plinkout/MIS_race/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn3.skincarotenoids_PLINK_covar2_inflated_1e-7.txt",
  race_ethn4 = "./Imputation/plinkout/MIS_race/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn4.skincarotenoids_PLINK_covar2_inflated_1e-7.txt"
)

chr_to_num <- function(x) {
  x <- gsub("^chr", "", as.character(x), ignore.case = TRUE)
  x <- toupper(x)
  
  y <- suppressWarnings(as.integer(x))
  y[x == "X"] <- 23
  y[x == "Y"] <- 24
  y[x %in% c("M", "MT")] <- 25
  
  return(y)
}

get_bp_from_snp <- function(x) {
  # SNP format expected: 2:206407078:T:TTGTG
  tmp <- strsplit(as.character(x), ":", fixed = TRUE)
  bp <- sapply(tmp, function(z) {
    if (length(z) >= 2) z[2] else NA
  })
  
  suppressWarnings(as.integer(bp))
}

lst <- lapply(names(files), function(r) {
  x <- read.table(
    files[[r]],
    header = TRUE,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  x <- x[, c("CHR", "SNP", "MAF")]
  
  # remove duplicated SNPs if present
  x <- x[!duplicated(x$SNP), ]
  
  names(x) <- c("CHR", "SNP", paste0(r, " Frequency"))
  
  return(x)
})

wide <- Reduce(
  function(a, b) merge(a, b, by = c("CHR", "SNP"), all = TRUE),
  lst
)

# Numeric chromosome sorting: chr1, chr2, chr3, ..., chr10, chr11, ..., chr22
wide$CHR_num <- chr_to_num(wide$CHR)
wide$BP <- get_bp_from_snp(wide$SNP)

wide <- wide[order(wide$CHR_num, wide$BP, wide$SNP), ]

# Add chr prefix to ID
wide$ID <- ifelse(
  grepl("^chr", wide$SNP, ignore.case = TRUE),
  wide$SNP,
  paste0("chr", wide$SNP)
)

# Plot-ready wide file: ID + frequency columns only
freq_cols <- grep(" Frequency$", names(wide), value = TRUE)

wide_plot <- wide[, c("ID", freq_cols)]
names(wide_plot) = c("ID", "Non-Hispanic Black", "Asian", "Non-Hispanic White", "Hispanic")

write.table(
  wide_plot,
  "./Imputation/plinkout/MIS_race/Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn.skincarotenoids_PLINK_covar2_inflated_1e-7.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = TRUE
)

