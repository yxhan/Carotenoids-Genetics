# skin-carotenoid-biomarker

Analysis code for **"Circulating composition, host biology, and ancestry-aware genetics shape a noninvasive carotenoid biomarker"**
(Han, Mwesigwa, Wu, Jilcott Pitts, Moran, Hanchard). <!-- TODO(authors): add journal/DOI/preprint link -->

The repository reproduces the analyses of the skin-carotenoid (Veggie Meter) paper: plasma-composition calibration and
composition-adjusted skin-plasma mismatch, host-factor models (BMI, cholesterol, hemoglobin and melanin indices),
independent replication and longitudinal analysis in the randomized Intervention cohort, SNP-heritability, ancestry
sensitivity of skin-score GWAS (PLINK diagnostic scans and GEMMA), and the covariate-adjusted follow-up of top-ranked variants.

The shared genotype pipeline (array QC, MDS ancestry, Michigan Imputation Server processing, base GEMMA runs) is documented
and versioned in the sister repository
[`plasma-carotenoid-genetics`](https://github.com/TODO-ORG/plasma-carotenoid-genetics) and is **not duplicated here**,
with the exception of a few scripts that contain both plasma and skin blocks (flagged in `docs/PIPELINE.md`).

> **Data are not included.** Individual-level data are human-subject data. See [`docs/DATA.md`](docs/DATA.md) for the expected inputs and data-access statement.

## How the code is organised

| Folder | Content |
|---|---|
| `scripts/01_host_factor_calibration` | calibration models, mismatch, host-factor models, replication, longitudinal mixed model (Figs. 1-2, Supp. Figs. S2-S7, Supp. Table S1) |
| `scripts/02_descriptive` | raincloud plots of skin score, plasma total, hemoglobin and melanin indices (Fig. 3A-D) |
| `scripts/03_genetic_inputs` | skin phenotype and covariate files for the genotyped 207-participant set |
| `scripts/04_plink_diagnostic_scans` | PLINK scans with/without ancestry components; Manhattan/Q-Q plots (Fig. 4A-F, Supp. Table S3) |
| `scripts/05_gemma_models` | GEMMA inputs, PC-set test, 207/203-participant model series, lead-variant follow-up and attenuation (Table 1, Fig. 5) |
| `scripts/06_ancestry_sensitive_variants` | group-specific allele frequencies / effects, public reference allele frequencies (Fig. 4G, Supp. Figs. S8-S9) |
| `scripts/07_heritability` | GCTA GREML for skin score, plasma total and mismatch (Fig. 3F) |

## Quick start

```bash
git clone https://github.com/TODO-ORG/skin-carotenoid-biomarker && cd skin-carotenoid-biomarker
cp config/config.sh.example config/config.sh      # edit the paths
set -a; . config/config.sh; set +a                # export the variables (R scripts read them from the environment)
bash bin/stage_scripts.sh                          # lays scripts out in the flat layout the legacy scripts expect
python3 tests/check_inputs.py "$CAROT_WORKDIR"     # verifies your input files against docs/DATA.md
```

Run the genotype pipeline of the plasma repository first (it produces `PLINK_output_v4/*`, `Imputation/plinkout/MIS/*`
and the MDS files this repository consumes), then follow `docs/PIPELINE.md`.

### Please read: how the scripts are meant to be run

R analysis scripts are written for interactive use (RStudio) from a project directory (`CAROT_WORKDIR`), with relative
paths such as `./supporting_files/...` and `./plots_skin/...`. HPC scripts target the NIH Biowulf cluster (Slurm +
environment modules). `scripts/05_gemma_models/RUNBOOK_50_skin_models_gemma_workflow.sh` is a run-book (commands plus
notes), not a single executable.

## Requirements

See [`docs/SOFTWARE.md`](docs/SOFTWARE.md).

## Citation, license

Please cite the paper (see `CITATION.cff`). Code is released under the MIT license (`LICENSE`).
Contact: yixing.han@nih.gov
