# plasma-carotenoid-genetics

Analysis code for **"Genetic ancestry and genotype-by-diet interactions shape plasma carotenoid metabolism in humans"**
(Han, Mwesigwa, Wu, Jilcott Pitts, Moran, Hanchard). <!-- TODO(authors): add journal/DOI/preprint link -->

This repository contains the scripts used to go from array genotypes, targeted-sequencing reads and plasma carotenoid
measurements to the results in the paper: genotype QC, ancestry (MDS) inference, imputation, GEMMA/PLINK GWAS,
cross-cohort meta-analysis (METAL), SNP-heritability (GCTA), genotype-by-dose models in the randomized intervention
cohort, and targeted sequencing (BWA/GATK/ANNOVAR). The companion repository
[`skin-carotenoid-biomarker`](https://github.com/TODO-ORG/skin-carotenoid-biomarker) reuses the genotype pipeline in this repository.

> **Data are not included.** Individual-level genotype, sequencing and phenotype data are human-subject data and cannot be
> shared publicly. See [`docs/DATA.md`](docs/DATA.md) for the expected inputs, file formats and the data-access statement.

## How the code is organised

Scripts are grouped by pipeline step in the order they are run (details and the mapping to figures/tables in
[`docs/PIPELINE.md`](docs/PIPELINE.md)):

| Folder | Content |
|---|---|
| `scripts/01_genotype_qc` | array QC with PLINK; QC plots; MDS scree |
| `scripts/02_ancestry` | merge with 1000 Genomes, MDS ancestry projection |
| `scripts/03_phenotype_preparation` | phenotype/covariate files, log2 transforms, normality tests |
| `scripts/04_descriptive_plots` | race/ethnicity distributions (Fig. 2B-C, Supp. Fig. S2) |
| `scripts/05_imputation` | pre-imputation preparation, Michigan Imputation Server post-processing, post-imputation QC |
| `scripts/06_gwas` | GEMMA linear mixed models; PLINK sensitivity scans |
| `scripts/07_gwas_plots` | Manhattan/Q-Q plots, LocusZoom regional plots |
| `scripts/08_followup_and_meta_analysis` | candidate selection, look-up in the Intervention cohort, METAL meta-analysis |
| `scripts/09_heritability` | GCTA GREML SNP-heritability and plot |
| `scripts/10_genotype_by_dose` | genotype x dose interaction models and figures |
| `scripts/11_targeted_sequencing` | BWA-MEM, GATK best practices, ANNOVAR, coverage |
| `scripts/12_outlier_figure` | plasma beta-cryptoxanthin vs skin-score outlier figure |

## Quick start

```bash
git clone https://github.com/TODO-ORG/plasma-carotenoid-genetics && cd plasma-carotenoid-genetics
cp config/config.sh.example config/config.sh      # edit the paths
set -a; . config/config.sh; set +a                # export the variables (R scripts read them from the environment)
bash bin/stage_scripts.sh                          # lays scripts out in the flat layout the legacy scripts expect
python3 tests/check_inputs.py "$PROJECT_DIR"       # verifies your input files against docs/DATA.md
```

Then run the steps in `docs/PIPELINE.md` in order.

### Please read: how the scripts are meant to be run

The code was developed over several years on the NIH Biowulf HPC cluster (Slurm + `module load` environment modules)
and on a laptop for plotting. Many `.sh` files are **annotated command logs**: they contain several alternative
code blocks (for example `SERVER=MIS` vs `SERVER=TOPMed`, one block per phenotype) and are intended to be run
block-by-block. Where a manual or web-based step is required (GenomeStudio clustering, Michigan Imputation Server
submission, SNPnexus/LocusZoom inputs, spreadsheet assembly of supplementary tables) it is listed in
`docs/PIPELINE.md`. The manuscript uses the **Michigan Imputation Server** (1000G Phase 3 v5, GRCh37); TOPMed branches
that remain in some logs were exploratory and are not used.

## Requirements

See [`docs/SOFTWARE.md`](docs/SOFTWARE.md). In short: PLINK 1.9/2, GEMMA, GCTA, METAL, bcftools, BWA, SAMtools, GATK 4,
ANNOVAR, bedtools/mosdepth, LocusZoom, and R with the packages listed there.

## Citation, license

Please cite the paper (see `CITATION.cff`). Code is released under the MIT license (`LICENSE`).
Contact: yixing.han@nih.gov
