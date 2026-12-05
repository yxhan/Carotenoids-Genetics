#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---

# this script is adopted from the associationAnalysisbyPLINK.sh and correcponding to the imputationServerDataAnalysis.sh generated files.
# tested models of 
# 1) SNPs only 
# 2) SNPs + covariates 
# 3) covariates only with "no-snp"
# 4) SNPs + covariates + C1
# 5) SNPs + covariates + C1-2
# 6) SNPs + covariates + C1-3
# 7) covariates C1-3 with "no-snp"
# 8) SNPs + covariates (no RACE)

# mode and modules
# NOTE: originally run in an interactive HPC session (sinteractive --mem=100g --cpus-per-task=8 --time=24:00:00); request equivalent resources on your system.
module load plink/1.9.0-beta4.4

# 1. input files and paths
WORKDIR=${PROJECT_DIR}
IMPDIR=${PROJECT_DIR}/Imputation
cd $IMPDIR

# SNP files
SERVER=MIS

SERVER=TOPMed

indir=$IMPDIR/plinkout/$SERVER
name=Merged_${SERVER}_Rsq03_SNPClean_SampleClean

mkdir $IMPDIR/plinkout/${SERVER}_race
outdir=$IMPDIR/plinkout/${SERVER}_race

# input files for subsetting race_ethn groups
####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn1.txt
race=race_ethn1

####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn2.txt
race=race_ethn2

####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn3.txt
race=race_ethn3

####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn4.txt
race=race_ethn4


# calculate the AF for each race_ethn group - 207 samples
plink \
--bfile $indir/$name \
--freq \
--out $outdir/$name.freq

# calculate the AF for each race_ethn group
plink \
--bfile $indir/$name \
--keep $PHENO \
--freq \
--out $outdir/$name.$race.freq

