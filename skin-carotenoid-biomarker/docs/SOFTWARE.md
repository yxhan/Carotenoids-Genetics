# Software

Versions below are those **stated in the manuscript** or recorded in the scripts (`module load` lines). Exact versions of
every R package were not recorded during development; run `sessionInfo()` and `renv::snapshot()` when you re-run the code
and commit the resulting lockfile together with your results.

## Command-line tools
| Tool | Version (source) |
|---|---|
| PLINK | 1.9 (`plink/1.9.0-beta4.4`) |
| GEMMA | 0.98.5 (manuscript); `module load GEMMA` |
| GCTA | 1.94.1 (manuscript); scripts load `GCTA` (version comment in `heritabilityAnalysis_mds*.sh`) |
| SNPnexus | v5 web service (gnomAD v4.1, NCBI ALFA release 4) |


## R (manuscript: R v4.3) packages used by the scripts
`car`, `data.table`, `dplyr`, `emmeans`, `ggdist`, `ggplot2`, `ggpubr`, `lmerTest`, `lmtest`, `moments`, `patchwork`, `qqman`, `readxl`, `reshape2`, `sandwich`, `scales`, `tibble`, `tidyr`, `tidyverse`, `viridis`; base/recommended: `grDevices`, `grid`, `stats`, `utils`

Install CRAN packages with `install.packages(c(...))`; `qqman`, `ggdist`, `emmeans`, `lmerTest`, `sandwich`, `lmtest`, `car`
are all on CRAN.
