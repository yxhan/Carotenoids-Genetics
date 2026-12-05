# Data

## Availability statement

<!-- TODO(authors): replace with the exact statement agreed with the IRB / data-access committee. -->
Individual-level genotype and phenotype data from the Study and Intervention cohorts (ClinicalTrials.gov NCT04056624) are human-subject
data protected by participant consent and cannot be deposited in a public repository. Access can be requested from the
corresponding authors. `tests/synthetic/` contains **synthetic** files with the expected structure for format checking only.

## Expected directory layout (under `CAROT_WORKDIR`, which may equal `PROJECT_DIR`)

```
CAROT_WORKDIR/
  supporting_files/                       # phenotype tables (below); outputs of scripts 01-03 and 05 are written here too
  PLINK_output_v4/                        # from the plasma repository: CarotenoidsGWAS_SNPClean_SampleClean.{bed,bim,fam}, *_MDS.mds
  PLINK_output_aim2/                      # from the plasma repository: aim2 MDS file
  Imputation/plinkout/MIS/                # Merged_MIS_Rsq03_SNPClean_SampleClean.*
  plots_skin/                             # figure output
  SNPnexus/skin_covar2_inflated/          # SNPnexus spreadsheets (see below)
```

## Input tables

| File | Description | Required columns |
|---|---|---|
| `supporting_files/Aim1datafile 10_1_2021_nem.csv` | Study-cohort phenotypes | `participant_id`, `race_ethn` (1 non-Hispanic Black, 2 Asian, 3 non-Hispanic White, 4 Hispanic), `sex_screening`, `age`, `site`, `bmi`, `bodyfat`, `Total_Cholesterol`, `dc_hemo_index`, `dc_mela_index`, `skincarotenoid`, `serumcarotenoid_mcg.dL`, `Serumalpha_Carotene_mcg.dL`, `SerumTotal_beta_Carotene_mcg.dL`, `SerumTotal_Lycopene_mcg.dL`, `Serumcryptoxanthin_mcg.dL`, `Serumlutein_zeaxanthin_mcg.dL`, `foodcarotenoid` (+ `food_*_wo_mcg.d`) |
| `supporting_files/parameters_from_Aim1datafile.txt` | `IID` -> PLINK `FID` map | `IID`, `FID` |
| `supporting_files/phenotype_from_Aim1datafile_skincarotenoid.txt` | skin phenotype in PLINK/GCTA format | `FID`, `IID`, `skincarotenoid` |
| `PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_MDS.mds` | aim1 ancestry components | `FID`, `IID`, `SOL`, `C1`-`C6` |
| `PLINK_output_aim2/CarotenoidsGWAS_A2_SNPClean_SampleClean_MDS.mds` | aim2 ancestry components | `FID`, `IID`, `SOL`, `C1`-`C6` |
| `supporting_files/VeggieMeterAim2_Data-10.10.2022.xlsx` (sheet `VeggieMeterAim2-GeneticsOfCarot`) | Intervention-cohort visits | `record_id`, `redcap_event_name`, `screener2_pptid`, `screener2_site`, `track_tx_group` (1 control, 2 moderate, 3 high), `screener2_sex`, `screener2_age`, `screener2_race`, plasma carotenoid columns, `dc2_arm_mi1-3`, `dc2_arm_hi1-3`, `dc2_avg_vm`, `dc2_avg_bmi3`, `Total_Cholesterol` |
| `supporting_files/foodcarotenoids_aim2.xlsx` | dietary carotenoids, Intervention cohort | `participantid`, `food_carotenoid`, species columns |
| `supporting_files/Aim 1 Participants in Aim 2.xlsx` | participants in both cohorts | `Participant ID` |
| `supporting_files/HeritabilityAnalysis.xlsx` | curated GCTA results used by the plot script (sheets `heritability_mds_all`, ...) | `Carotenoid_label`, `Whole_Cohort_Heritability`, ... |
| `SNPnexus/skin_covar2_inflated/*.xlsx` | SNPnexus allele-frequency downloads | `ID`, gnomAD population frequency columns (`AFR Frequency`, `AMR Frequency`, `EAS Frequency`, `NFE Frequency`, `SAS Frequency`, ...); ALFA columns `AFA`, `AFR`, `EAS`, `SAS`, `LAC`, `LEN`, `EUR` |

Participant identifiers have the form `PA####`. A few scripts contain hard-coded identifiers for manual ancestry-group reassignments
(`parseParameters_split_skin.R`, `plotMetadata_split_skin_v2_MultipleModels.R`). <!-- TODO(authors): decide whether to move these to a data file before release -->

## Synthetic example files and format check

```bash
python3 tests/make_synthetic_inputs.py tests/synthetic    # regenerate synthetic files
python3 tests/check_inputs.py tests/synthetic             # validate structure (also run it on your real data directory)
```
