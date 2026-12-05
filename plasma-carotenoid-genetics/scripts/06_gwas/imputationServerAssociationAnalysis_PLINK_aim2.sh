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
# 5) SNPs + covariates + C1-2

# mode and modules
# NOTE: originally run in an interactive HPC session (sinteractive --mem=80g --cpus-per-task=8 --time=8:00:00); request equivalent resources on your system.
module load plink/1.9.0-beta4.4

# 1. input files and paths
WORKDIR=${PROJECT_DIR}

IMPDIR=${PROJECT_DIR}/Imputation
IMPDIR2=${PROJECT_DIR}/Imputation_aim2
cd $IMPDIR2

# SNP files
SERVER=MIS
#SERVER=TOPMed

indir=$IMPDIR2/plinkout/$SERVER
name=Merged_A2_${SERVER}_Rsq03_SNPClean_SampleClean

########################################## formatting pheno and covariates files ##############################################
## phenotype and covariate files, reformat to FID/IID to match with the imputed file (similar FID and IID)
## formatting phenotype file
for f in $IMPDIR2/supporting_files/*Aim2only*; do
    fName=$(basename "$f" | cut -d . -f 1)
    echo "$fName"
    sed -e 's/IID/FID/' -e 's/IID.1/IID/' $f > "$IMPDIR2/supporting_files/$fName.updated.txt"
done
########################################## formatting pheno and covariates files ########################################################

################################## phenotype: scaled serum carotenoids and Serum carotenoid Species ###################################
#### Model testing: Serum carotenoid Species = [genetic variables] + AGE+ SEX + BMI + RACE_ETHN + food carotenoid species
#### phenotype:     Serum carotenoid Species 
#### covariates:     FID     IID	 AGE	SEX	    BMI	    RACE_ETHN	food carotenoid species
#### covariates_mds: FID     IID     AGE    SEX     BMI     food carotenoid species  C1      C2      C3
####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_log2_serumcarotenoid.updated.txt
phenotype=log2_serumcarotenoid

COVAR=$IMPDIR2/supporting_files/covariates_Aim2only_log2_foodcarotenoid.updated.txt
COVAR_MDS=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_foodcarotenoid.updated.txt
COVAR2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_foodcarotenoid.updated.txt


####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_log2_SerumalphaCarotene.updated.txt
phenotype=log2_SerumalphaCarotene

COVAR=$IMPDIR2/supporting_files/covariates_Aim2only_log2_food_acar.updated.txt
COVAR_MDS=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_food_acar.updated.txt
COVAR2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_food_acar.updated.txt


####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_log2_SerumTotal_beta_Carotene.updated.txt
phenotype=log2_SerumTotal_beta_Carotene

COVAR=$IMPDIR2/supporting_files/covariates_Aim2only_log2_food_bcar.updated.txt
COVAR_MDS=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_food_bcar.updated.txt
COVAR2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_food_bcar.updated.txt


####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_log2_Serumcryptoxanthin.updated.txt
phenotype=log2_Serumcryptoxanthin

COVAR=$IMPDIR2/supporting_files/covariates_Aim2only_log2_food_bcryp.updated.txt
COVAR_MDS=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_food_bcryp.updated.txt
COVAR2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_food_bcryp.updated.txt

# Model 5
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-7 \
--out $indir/$name.$phenotype.covar_mds_c2

####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_log2_Serumlutein_zeaxanthin.updated.txt
phenotype=log2_Serumlutein_zeaxanthin

COVAR=$IMPDIR2/supporting_files/covariates_Aim2only_log2_food_lut.updated.txt
COVAR_MDS=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_food_lut.updated.txt
COVAR2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_food_lut.updated.txt

# Model 5
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-7 \
--out $indir/$name.$phenotype.covar_mds_c2
####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_log2_SerumTotal_Lycopene.updated.txt
phenotype=log2_SerumTotal_Lycopene

COVAR=$IMPDIR2/supporting_files/covariates_Aim2only_log2_food_lyco.updated.txt
COVAR_MDS=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_food_lyco.updated.txt
COVAR2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_food_lyco.updated.txt

# Model 5
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-7 \
--out $indir/$name.$phenotype.covar_mds_c2
####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_skincarotenoid.updated.txt
phenotype=skincarotenoid

COVAR=$IMPDIR2/supporting_files/covariates_Aim2only_log2_foodcarotenoid_forSkin.updated.txt
COVAR_MDS=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_foodcarotenoid_forSkin.updated.txt
COVAR2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_foodcarotenoid_forSkin.updated.txt
# Model 5
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-7 \
--out $indir/$name.$phenotype.covar_mds_c2
################################## Models ###################################
# Model test

# Model 5
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-7 \
--out $indir/$name.$phenotype.covar_mds_c2
################################## Models ###################################







##################################### plotting #####################################
# plot and get the low p-value SNPs
more Merged_MIS_Rsq03_SNPClean_SampleClean.log2_serumcarotenoid.snps.assoc.linear | awk '{print $1, $2, $12}' | sort -k 3

# write below scripts to 12_run_plot_association_imputation.sh
#!/bin/bash
module load R
Rscript ${PROJECT_DIR}/scripts/12_plot_association_MIS.R
Rscript ${PROJECT_DIR}/scripts/12_plot_association_TOPMed.R

# submit as sbatch job
sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/12_run_plot_association_imputation.sh

##################################### plotting #####################################


##### concatenate *sig files into one for significant SNPs analysis
awk 'BEGIN{OFS=","} {print FILENAME,$0}' ./plinkout/MIS/*sig > Merged_MIS_Rsq03_SNPClean_SampleClean.PLINK.sig
awk 'BEGIN{OFS=","} {print FILENAME,$0}' ./plinkout/TOPMed/*sig > Merged_TOPMed_Rsq03_SNPClean_SampleClean.PLINK.sig
awk 'BEGIN{OFS=","} {print FILENAME,$0}' ./output/*MIS*sig > Merged_MIS_Rsq03_SNPClean_SampleClean.GEMMA.sig
awk 'BEGIN{OFS=","} {print FILENAME,$0}' ./output/*TOPMed*sig > Merged_TOPMed_Rsq03_SNPClean_SampleClean.GEMMA.sig 

grep "Genomic inflation" ./plinkout/MIS/*log > Merged_MIS_Rsq03_SNPClean_SampleClean.PLINK.gif
grep "Genomic inflation" ./plinkout/TOPMed/*log > Merged_TOPMed_Rsq03_SNPClean_SampleClean.PLINK.gif
awk 'BEGIN{OFS=","} {print FILENAME,$0}' ./output/*MIS*gif > Merged_MIS_Rsq03_SNPClean_SampleClean.GEMMA.gif
awk 'BEGIN{OFS=","} {print FILENAME,$0}' ./output/*TOPMed*gif > Merged_TOPMed_Rsq03_SNPClean_SampleClean.GEMMA.gif

## concatenate SNPnexus result into one file
find . -type f -name '*.txt' -print | while read filename; do
    printf '%s\n'
    echo "$filename"
    cat "$filename"
done > ../TOPMed10E-7_SNPnexus.txt
