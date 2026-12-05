# Software

Versions below are those **stated in the manuscript** or recorded in the scripts (`module load` lines). Exact versions of
every R package were not recorded during development; run `sessionInfo()` and `renv::snapshot()` when you re-run the code
and commit the resulting lockfile together with your results.

## Command-line tools
| Tool | Version (source) |
|---|---|
| PLINK | 1.9 (`plink/1.9.0-beta4.4` in scripts; manuscript: v1.9); PLINK 2 alpha used only to convert 1000 Genomes |
| GEMMA | 0.98.5 (manuscript); `module load GEMMA` in scripts |
| GCTA | 1.94.1 (manuscript and script comment) |
| METAL | `module load metal` (2020-05-05 per script comment) |
| bcftools / vcftools | `module load bcftools`; VCFtools 0.1.15 (manuscript) |
| EAGLE / Michigan Imputation Server | EAGLE 2.4, 1000G Phase 3 v5 GRCh37 (web service) |
| checkVCF.py, vcfCooker (gotcloud), HRC-1000G-check-bim | cloned/downloaded inside `scripts/05_imputation/imputationServer_*.sh` |
| BWA-MEM | `-M -O 30 -E 4 -T 20 -v 3` (manuscript and script) |
| SAMtools | 1.5 (manuscript) |
| GATK | 4.2.1.0 (`module load GATK/4.2.1.0`) |
| ANNOVAR | 2020-06-08 (manuscript); `module load annovar` |
| bedtools / mosdepth / CrossMap | `module load` in `getCoverage.sh` |
| LocusZoom | `module load locuszoom` (1000G March 2012 hg19 reference) |
| SNPnexus | web service (annotation of nearest genes) |


## R (manuscript: R v4.3) packages used by the scripts
`data.table`, `dplyr`, `ggplot2`, `ggpubr`, `ggrepel`, `moments`, `patchwork`, `qqman`, `readxl`, `stringr`, `tibble`, `tidyverse`, `viridis`; base/recommended: `grDevices`

Install CRAN packages with `install.packages(c(...))`; `qqman`, `ggdist`, `emmeans`, `lmerTest`, `sandwich`, `lmtest`, `car`
are all on CRAN.
