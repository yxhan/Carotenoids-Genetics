# Data

## Availability statement

<!-- TODO(authors): replace with the exact statement agreed with the IRB / data-access committee, e.g. dbGaP accession
or controlled-access procedure. -->
Individual-level genotypes, targeted-sequencing reads and phenotype data from the Study and Intervention cohorts
(ClinicalTrials.gov NCT04056624) are human-subject data protected by participant consent and cannot be deposited in a public
repository. Access can be requested from the corresponding authors (see README). Summary statistics: TODO(authors).
`tests/synthetic/` contains **synthetic** files with the expected structure for format checking only.

## Expected directory layout (under `PROJECT_DIR`)

The legacy scripts use these relative locations (names kept from the original project):

```
PROJECT_DIR/
  GenomeStudio_output/PLINK_031121_0832/NMGTH3A_ALL.{ped,map}      # aim1 raw export (PLINK format)
  GenomeStudio_output/PLINK_280423_0413/NMGTH3A2.{ped,map}         # aim2 raw export
  PLINK_output_v4/            # aim1 QC output  (RAW_DATA.*, CarotenoidsGWAS_SNPClean_SampleClean.*, *_MDS.mds)
  PLINK_output_aim2/          # aim2 QC output
  Imputation/                 # aim1 imputation: data/, output/MIS/, plinkout/MIS/, supporting_files/
  Imputation_aim2/            # aim2 imputation (same sub-structure)
  MetaAnalysis/               # METAL inputs/outputs
  supporting_files/           # phenotype / covariate tables (see below), samples2exclude*.txt
  scripts/                    # created by bin/stage_scripts.sh
```

## Input tables

| File (in `supporting_files/`) | Description | Required columns |
|---|---|---|
| `Aim1datafile 10_1_2021_nem.csv` | Study-cohort phenotypes and covariates | `participant_id`, `race_ethn` (1 non-Hispanic Black, 2 Asian, 3 non-Hispanic White, 4 Hispanic), `sex_screening`, `age`, `bmi`, `site`, `skincarotenoid`, `serumcarotenoid_mcg.dL`, `Serumalpha_Carotene_mcg.dL`, `SerumTotal_beta_Carotene_mcg.dL`, `SerumTotal_Lycopene_mcg.dL`, `Serumcryptoxanthin_mcg.dL`, `Serumlutein_zeaxanthin_mcg.dL`, `foodcarotenoid`, `food_bcar_wo_mcg.d`, `food_acar_wo_mcg.d`, `food_bcryp_wo_mcg.d`, `food_lyco_wo_mcg.d`, `food_lut_wo_mcg.d` |
| `parameters_from_Aim1datafile.txt` | maps `IID` (= `PA` + `participant_id`) to PLINK `FID` | `IID`, `FID` |
| `*_MDS.mds` (PLINK `--mds-plot` output, aim1 and aim2) | ancestry components | `FID`, `IID`, `SOL`, `C1`-`C6` |
| `VeggieMeterAim2_Data-10.10.2022.xlsx` (sheet `VeggieMeterAim2-GeneticsOfCarot`) | Intervention-cohort visits | `record_id`, `redcap_event_name` (baseline / week 3 / week 6), `screener2_pptid`, `screener2_site`, `track_tx_group` (1 control, 2 moderate, 3 high), `screener2_sex`, `screener2_age`, `screener2_race`, plasma carotenoid columns, `dc2_avg_bmi3`, `Total_Cholesterol` |
| `foodcarotenoids_aim2.xlsx` | dietary carotenoids, Intervention cohort | `participantid`, `food_carotenoid`, species columns |
| `Aim 1 Participants in Aim 2.xlsx` | participants enrolled in both cohorts (excluded from the 110 non-overlapping set) | `Participant ID` |
| `samples2exclude*.txt` | sample exclusions from QC (relatedness, heterozygosity, sex mismatch) | `FID IID` |
| `184163_870_amplicon_targets_BCM.csv` | AmpliSeq amplicon target design (vendor file) | vendor format |

Other inputs: 1000 Genomes phase 3 (PLINK 2 format, downloaded by `02_ancestry`), HRC site list and `HRC-1000G-check-bim`
(downloaded by `05_imputation`), GRCh37/GRCh38 genome indices and GATK resource bundle, ANNOVAR databases.

Participant identifiers have the form `PA####`. Some scripts contain hard-coded identifiers for manual ancestry-group
reassignments, figure labels and sample lists (e.g. `parseParameters_split_plasma.R`, `plotPLINK_QC_v4.R`,
`plot_CryptoxanthinSkinCarotenoid.R`, `09_GATK_GenomicsDBImport.sh`); they should be replaced by a data file
if the identifiers are considered sensitive. <!-- TODO(authors): decide before release -->

## Synthetic example files and format check

```bash
python3 tests/make_synthetic_inputs.py tests/synthetic    # regenerate synthetic files
python3 tests/check_inputs.py tests/synthetic             # validate structure (also run it on your real data directory)
```
