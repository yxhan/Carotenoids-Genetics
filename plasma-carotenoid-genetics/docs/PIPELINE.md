# Pipeline and mapping to the manuscript

Cohort naming used in file names: **aim1 = Study Cohort** (cross-sectional, n=213; 207 after QC), **aim2 = Intervention Cohort**
(6-week randomized trial, n=162; 110 non-overlapping participants used for baseline follow-up).
Folder names refer to `scripts/<folder>/`. "Manual/external" marks steps that are not scripted.

| # | Folder | Script(s) | Cohort | What it does | Manuscript item |
|---|---|---|---|---|---|
| 0 | - | *(manual)* GenomeStudio v2.0.5 clustering, PLINK Exporter | both | raw array calls to PLINK files | Supp. Methods "DNA processing and genotyping" |
| 1 | `01_genotype_qc` | `getQCbyPLINK_v4.sh`, `getQCbyPLINK_aim2.sh` | aim1 / aim2 | SNP/sample QC (MAF 0.05, HWE 0.001, missingness 0.1, heterozygosity, sex check, IBD) | Supp. Methods "SNP and individual QC" |
| 1b | `01_genotype_qc` | `plotPLINK_QC_v4.R`, `plotPLINK_QC_aim2.R` | aim1 / aim2 | QC plots, MDS, scree | Supp. Fig. S1 |
| 2 | `02_ancestry` | `ancestryEstimatebyPLINK_v4.sh` (+ merge section of `plotPLINK_QC_v4.R`) | aim1 | merge with 1000 Genomes phase 3, MDS, projection | Fig. 2A |
| 3 | `03_phenotype_preparation` | `parseParameters_split_plasma.R`, `21_parseParameters_aim2.R` | aim1 / aim2 | phenotype + covariate files, log2 transforms, ancestry-group files, Shapiro-Wilk, EAS/SAS density | Supp. Table S3 (console output), Supp. Fig. S3 |
| 4 | `04_descriptive_plots` | `plotMetadata_split_plasma_skin.R` | aim1 | race/ethnicity density plots, Welch tests | Fig. 2B-C, Supp. Fig. S2 |
| 5a | `05_imputation` | `imputationServer_v2.sh`, `imputationServer_aim2.sh`, `05_vcfCooker.swarm`, `06_sortzipVCF.swarm`, `07_checkVCF.swarm` | aim1 / aim2 | HRC/1000G check, VCF creation, checkVCF | Methods "Genotyping, quality control, and imputation" |
| 5b | - | *(manual)* Michigan Imputation Server submission (1000G Phase 3 v5, GRCh37, EAGLE 2.4) | both | imputation | Methods |
| 5c | `05_imputation` | `imputationServerDataAnalysis.sh`, `imputationServerDataAnalysis_aim2.sh`, `11_imputation_plink_merge_MIS.sh` | aim1 / aim2 | dose VCF to PLINK, r2 >= 0.3 filter, merge, sample exclusion | 7,467,403 SNPs |
| 5d | `05_imputation` | `imputationServerDataQC.sh`, `imputationServerDataQC_aim2.sh`, `imputationQC.R` | aim1 / aim2 | variant counts by MAF / r2 | Supp. Methods (support) |
| 6a | `06_gwas` | `imputationServerAssociationAnalysis_GEMMA.sh` + `13_run_imputation_association_MIS_log2_*_gemma.sh` | aim1 | GEMMA `-gk 2`, `-lmm 4` for each plasma carotenoid | Fig. 3, Table 1, Supp. Fig. S5, Supp. Table S5 |
| 6b | `06_gwas` | `imputationServerAssociationAnalysis_GEMMA_aim2.sh`, `22_run_imputationServerAssociationAnalysis_GEMMA_aim2.sh` | aim2 (110) | same models in non-overlapping Intervention participants | follow-up / meta-analysis input |
| 6c | `06_gwas` | `imputationServerAssociationAnalysis_PLINK.sh`, `imputationServerAssociationAnalysis_PLINK_aim2.sh` | aim1 / aim2 | PLINK sensitivity scans | Methods "GWAS" (sensitivity) |
| 7a | `07_gwas_plots` | `13_plot_association_gemma_MIS_v3.R`, `12_plot_association_MIS_v4.R`, `12_run_plot_association_MIS_v4.sh` | aim1 | Manhattan and Q-Q plots | Fig. 3A, Supp. Fig. S5A-B |
| 7b | `07_gwas_plots` | `plot_locuszoom.sh` | aim1 | regional plots (hg19) | Fig. 3B-C, Supp. Fig. S5C; *(manual)* LocusZoom input tables |
| 8 | `08_followup_and_meta_analysis` | `select_var_from_imputed*.R`, `select_aim1_var_from_aim2.R`, `getSigfiles.sh`, `check_genotype.sh` | both | candidate variant extraction and look-up | Table 1, Supp. Tables S5-S6 |
| 8b | `08_followup_and_meta_analysis` | `METALanalysis.sh`, `metal_templates/*.txt`, `Merge_meta_association.R` | both | cross-cohort meta-analysis with METAL and merge | Table 1 (`P_meta`), Supp. Table S5 |
| 9 | `09_heritability` | `heritabilityAnalysis_mds.sh`, `plotHeritability_split_plasma_skin.R` | aim1 | GCTA GRM + REML; plot | Supp. Table S4, Supp. Fig. S4 |
| 10 | `10_genotype_by_dose` | `20_parse_data_aim2_dosage.R`, `specific_SNP_association_analysis.sh`, `20_parse_data_aim2_dosage_GEMMA.R`, `20_parse_data_aim2_dosage_GEMMA_GxE_V3_split_plasma_skin.R` | aim2 | week-6 phenotype, candidate-SNP genotypes, genotype x dose models and figures | Fig. 4, Supp. Fig. S6, Supp. Table S6 |
| 11a | `11_targeted_sequencing` | `targetSequencingAnalysis.sh`, `targetSequencingAnalysis_Aim2Data.sh`, `09_GATK_GenomicsDBImport.sh`, `11_picard_gatherVCFs.sh`, `13_GATK_ApplyVQSR.sh` | aim1 / aim2 | BWA-MEM, merge, duplicate marking, BQSR, HaplotypeCaller (GVCF), joint genotyping, VQSR, ANNOVAR | Methods "Targeted sequencing" |
| 11b | `11_targeted_sequencing` | `getCoverage.sh`, `plotCoverage.R`, `calculate.awk`, `median.awk` | aim1 | per-base / per-gene coverage on the 35-gene panel | Supp. Table S7 |
| 12 | `12_outlier_figure` | `plot_CryptoxanthinSkinCarotenoid.R` | aim1 | plasma beta-cryptoxanthin vs skin score, labelled outliers | outlier figure |

## Manual or external steps

GenomeStudio clustering; Michigan Imputation Server submission and download; SNPnexus annotation; GTEx look-ups;
hand-built LocusZoom input tables; spreadsheet assembly of Supplementary Tables S1-S9 and Table 1 from the script outputs; study-design
schematic (Fig. 1).

## Not yet scripted in this release

<!-- TODO(authors): add scripts or delete once covered -->
- Targeted-sequencing association testing (Variant Association Tool / VCFtools filtering, regression, Benjamini-Hochberg), the PKD1L2-BCO1 regional figure and Supp. Table S8
- Rare-variant outlier screen (> 2 SD), in-silico deleteriousness annotation and Supp. Table S9; Supp. Fig. S7
- Final assembly of Supp. Tables S1, S2, S4, S6, S7 (currently spreadsheet-based)
