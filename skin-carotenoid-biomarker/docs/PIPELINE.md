# Pipeline and mapping to the manuscript

Cohort naming used in file names: **aim1 = Study Cohort** (n=213; 211 complete cases; 207 genetic core; 203 complete-case GWAS
series), **aim2 = Intervention Cohort** (n=162; non-overlapping subset used for replication and longitudinal analysis).

## Upstream (plasma repository)

Run these from [`plasma-carotenoid-genetics`](https://github.com/TODO-ORG/plasma-carotenoid-genetics) first:
`01_genotype_qc` (array QC), `02_ancestry` (MDS), `05_imputation` (Michigan Imputation Server processing, r2 >= 0.3),
`09_heritability` (GRM). They produce `PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean.*`,
`..._MDS.mds`, `PLINK_output_aim2/*_MDS.mds` and `Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.*`.

## This repository

| # | Folder | Script(s) | Cohort | What it does | Manuscript item |
|---|---|---|---|---|---|
| 1 | `01_host_factor_calibration` | `plotMetadata_split_skin_v2_MultipleModels.R` | aim1 | calibration models (Basic, +lycopene fraction, Field, Research), species-fraction comparison, mismatch, host-factor models (IQR scaling, HC3 CIs, conditional block partial R2, body-fat sensitivity), influence diagnostics, non-lycopene sensitivity | Fig. 1B-C, Fig. 2A-B (Study), Fig. 3E, Supp. Figs. S2-S5, S7, Supp. Table S1 |
| 2 | `01_host_factor_calibration` | `plotMetadata_split_skin_v2_MultipleModels_aim2.R` | aim2 | cohort-specific recalibration, host-factor replication, longitudinal mismatch with fixed baseline coefficients, mixed model, ICC, Spearman | Fig. 2A-D (Intervention), Supp. Fig. S6 |
| 3 | `01_host_factor_calibration` | `plotMetadata_split_skin_v2_combined_cohort_host_factors.R` | both | combine the two host-factor results | Fig. 2A-B |
| 4 | `02_descriptive` | `raincloud_plots.R` | aim1 | raincloud plots and Welch ANOVA | Fig. 3A-D |
| 5 | `03_genetic_inputs` | `parseParameters_split_skin.R` | aim1 | skin phenotype / covariate files for the genotyped set | inputs to steps 6-9 |
| 6 | `04_plink_diagnostic_scans` | `imputationServerAssociationAnalysis_PLINK.sh`, `associationAnalysisbyPLINK_v4_runAll.sh` | aim1 | PLINK scans of skin score and plasma total with / without ancestry components (imputed and genotyped data) | Fig. 4A-F, Supp. Table S3 |
| 7 | `04_plink_diagnostic_scans` | `12_plot_association_MIS_v4.R`, `12_run_plot_association_MIS_v4.sh` | aim1 | Manhattan and Q-Q plots | Fig. 4A-F |
| 8 | `05_gemma_models` | `50_generate_gemma_inputs_from_meta.R`, `RUNBOOK_50_skin_models_gemma_workflow.sh` | aim1 | GEMMA inputs for the 207 / 203 participant sets | Methods |
| 9 | `05_gemma_models` | `51_run_gemma_pcset_test.sh`, `52_*`, `53_*` | aim1 | C1-C3 vs C1-C6 comparison | Methods (diagnostic assessment) |
| 10 | `05_gemma_models` | `54_run_imputation_association_MIS_skincarotenoid_gemma.sh` | aim1 | GEMMA model series (base, +plasma, +food, +BMI, +cholesterol, +Hb, +melanin, combinations) | Supp. Table S4, Table 1 |
| 11 | `05_gemma_models` | `54_run_gemma_frac_lycopene_models_full203.{sbatch,sh}`, `54_prepare_frac_lycopene_models_full203.R` | aim1 | lycopene-fraction models | Fig. 5A |
| 12 | `05_gemma_models` | `55_consolidate_gemma_results.R`, `55_postgwas_quantitative_followup_v2.R`, `55_update_postgwas_with_frac_lycopene.{sh,sbatch}` | aim1 | lead variants, attenuation matrix, skin-vs-plasma effects | Table 1, Fig. 5 |
| 13 | `06_ancestry_sensitive_variants` | `imputationServerAssociationAnalysis_PLINK_race_ethn_freq.sh`, `select_var_from_assoc.R`, `16_merge_files.R`, `16_plot_af.R` | aim1 | group-specific allele frequencies; public reference frequencies (gnomAD, ALFA) | Fig. 4G, Supp. Fig. S9 |
| 14 | `06_ancestry_sensitive_variants` | `imputationServerAssociationAnalysis_PLINK_race_ethn.sh`, `15_plot_beta.R` | aim1 | group-specific variant effects | Supp. Fig. S8 |
| 15 | `07_heritability` | `heritabilityAnalysis_mds.sh`, `heritabilityAnalysis_mds_skin_discordance.sh`, `plotHeritability_split_plasma_skin.R` | aim1 | GCTA GREML for skin score, plasma total, mismatch | Fig. 3F |

Scripts in `04_plink_diagnostic_scans` (`imputationServerAssociationAnalysis_PLINK.sh`, `12_plot_association_MIS_v4.*`) and
`07_heritability` (`heritabilityAnalysis_mds.sh`, `plotHeritability_split_plasma_skin.R`) are identical to the copies in the plasma
repository because they contain both plasma and skin blocks.

## Manual or external steps

SNPnexus v5 queries (gnomAD v4.1, ALFA release 4) whose spreadsheet outputs feed `16_plot_af.R`; spreadsheet curation of
heritability results (`HeritabilityAnalysis.xlsx`); construction of the ancestry-sensitive variant list; study-design
schematic (Fig. 1A, Supp. Fig. S1); assembly of Supp. Tables S2 and S4.

## Not yet scripted in this release

<!-- TODO(authors): add scripts or delete once covered -->
- Final Fig. 5 plotting scripts (`18_plot_postgwas_from_tables_v2.R`, referenced by `55_update_postgwas_with_frac_lycopene.sh`, was not in the development folder)
- Script that builds the P < 1e-7 ancestry-sensitive variant list
- Extraction of PLINK genomic-inflation factors for Supp. Table S3 (values are copied from the PLINK `--adjust` logs)
