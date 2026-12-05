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
## 3) covariates only with "no-snp" # not applicable for GEMMA
# 4) SNPs + covariates + C1
# 5) SNPs + covariates + C1-2
# 6) SNPs + covariates + C1-3
# #7) covariates C1-3 with "no-snp" # not applicable for GEMMA
# 8) SNPs + covariates (no RACE)


# mode and modules
# NOTE: originally run in an interactive HPC session (sinteractive --mem=200g --cpus-per-task=12 --time=6:00:00); request equivalent resources on your system.
module load GEMMA
module load plink

# 1. input files and paths
IMPDIR=${PROJECT_DIR}/Imputation
cd $IMPDIR

# SNP files
SERVER=MIS

# SERVER=TOPMed   # (not used for the manuscript; MIS = Michigan Imputation Server)

indir=$IMPDIR/plinkout/$SERVER
name=Merged_${SERVER}_Rsq03_SNPClean_SampleClean

WORKDIR=${PROJECT_DIR}

########################################## formatting pheno and covariates files ##############################################

## formatting phenotype file
for f in $(ls $IMPDIR/supporting_files/phenotype_from_Aim1datafile_*); do
      if awk -F "\t" 'NF==3' "$f"; then
            fName=$(basename $f | cut -d . -f 1)
            echo $fName
            sort -k 2 $f | awk '{print $3}' | tail -n+2 > $IMPDIR/supporting_files/${fName}_gemma.txt
      else
            continue
      fi
done

## formatting covariates files: add intercept, remove FID and IID, remove column names
## ls $WORKDIR/supporting_files/covariates*log2_*
for c in $(ls $IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_*); do
      cName=$(basename $c | cut -d . -f 1)
      echo $cName
      awk '{$1="1" FS $1;}1' OFS="\t" $c | sort -k 2 | awk '{print $1,$4,$5,$6,$7,$8}' OFS="\t" | tail -n+2 \
      > $IMPDIR/supporting_files/${cName}_gemma.txt
done

##
for c in $(ls $IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_*); do
      cName=$(basename $c | cut -d . -f 1)
      echo $cName
      awk '{$1="1" FS $1;}1' OFS="\t" $c | sort -k 2 | awk '{print $1,$4,$5,$6,$7}' OFS="\t" | tail -n+2 \
      > $IMPDIR/supporting_files/${cName}_gemma.txt
done

##
for c in $(ls $IMPDIR/supporting_files/covariates_mds_v4_log2_*); do
      cName=$(basename $c | cut -d . -f 1)
      cName1=$(basename $c | cut -d _ -f 1-2)
      cName2=$(basename $c | cut -d . -f 1 | cut -d _ -f 3-6)
      echo $cName1 $cName2
      awk '{$1="1" FS $1;}1' OFS="\t" $c | sort -k 2 | awk '{print $1,$4,$5,$6,$7,$8,$9,$10}' OFS="\t" | tail -n+2 \
      > $IMPDIR/supporting_files/${cName}_gemma.txt

      awk '{$1="1" FS $1;}1' OFS="\t" $c | sort -k 2 | awk '{print $1,$4,$5,$6,$7,$8}' OFS="\t" | tail -n+2 \
      > $IMPDIR/supporting_files/${cName1}_c1_${cName2}_gemma.txt

      awk '{$1="1" FS $1;}1' OFS="\t" $c | sort -k 2 | awk '{print $1,$4,$5,$6,$7,$8,$9}' OFS="\t" | tail -n+2 \
      > $IMPDIR/supporting_files/${cName1}_c2_${cName2}_gemma.txt
done
########################################## formatting pheno and covariates files ##############################################

################### phenotype: scaled serum carotenoids and Serum carotenoid Species and phenotype=skincarotenoid #######################

#### Model testing: Serum carotenoid Species = [genetic variables] + AGE+ SEX + BMI + RACE_ETHN + food carotenoid species
#### phenotype:     Serum carotenoid Species 
#### covariates:     FID     IID	 AGE	SEX	    BMI	    RACE_ETHN	food carotenoid species
#### covariates_mds: FID     IID     AGE    SEX     BMI     food carotenoid species  C1      C2      C3
####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_serumcarotenoid_gemma.txt
phenotype=log2_serumcarotenoid

covar=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_gemma.txt
covar_mds_c1=$IMPDIR/supporting_files/covariates_mds_c1_v4_log2_foodcarotenoid_gemma.txt
covar_mds_c2=$IMPDIR/supporting_files/covariates_mds_c2_v4_log2_foodcarotenoid_gemma.txt
covar_mds=$IMPDIR/supporting_files/covariates_mds_v4_log2_foodcarotenoid_gemma.txt
covar2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_gemma.txt


###
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_SerumalphaCarotene_gemma.txt
phenotype=log2_SerumalphaCarotene

covar=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_food_acar_gemma.txt
covar_mds_c1=$IMPDIR/supporting_files/covariates_mds_c1_v4_log2_food_acar_gemma.txt
covar_mds_c2=$IMPDIR/supporting_files/covariates_mds_c2_v4_log2_food_acar_gemma.txt
covar_mds=$IMPDIR/supporting_files/covariates_mds_v4_log2_food_acar_gemma.txt
covar2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_acar_gemma.txt


####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_beta_Carotene_gemma.txt
phenotype=log2_SerumTotal_beta_Carotene

covar=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_food_bcar_gemma.txt
covar_mds_c1=$IMPDIR/supporting_files/covariates_mds_c1_v4_log2_food_bcar_gemma.txt
covar_mds_c2=$IMPDIR/supporting_files/covariates_mds_c2_v4_log2_food_bcar_gemma.txt
covar_mds=$IMPDIR/supporting_files/covariates_mds_v4_log2_food_bcar_gemma.txt
covar2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_bcar_gemma.txt


####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_Serumcryptoxanthin_gemma.txt
phenotype=log2_Serumcryptoxanthin

covar=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_food_bcryp_gemma.txt
covar_mds_c1=$IMPDIR/supporting_files/covariates_mds_c1_v4_log2_food_bcryp_gemma.txt
covar_mds_c2=$IMPDIR/supporting_files/covariates_mds_c2_v4_log2_food_bcryp_gemma.txt
covar_mds=$IMPDIR/supporting_files/covariates_mds_v4_log2_food_bcryp_gemma.txt
covar2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_bcryp_gemma.txt


####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_Serumlutein_zeaxanthin_gemma.txt
phenotype=log2_Serumlutein_zeaxanthin

covar=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_food_lut_gemma.txt
covar_mds_c1=$IMPDIR/supporting_files/covariates_mds_c1_v4_log2_food_lut_gemma.txt
covar_mds_c2=$IMPDIR/supporting_files/covariates_mds_c2_v4_log2_food_lut_gemma.txt
covar_mds=$IMPDIR/supporting_files/covariates_mds_v4_log2_food_lut_gemma.txt
covar2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_lut_gemma.txt


####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_Lycopene_gemma.txt
phenotype=log2_SerumTotal_Lycopene

covar=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_food_lyco_gemma.txt
covar_mds_c1=$IMPDIR/supporting_files/covariates_mds_c1_v4_log2_food_lyco_gemma.txt
covar_mds_c2=$IMPDIR/supporting_files/covariates_mds_c2_v4_log2_food_lyco_gemma.txt
covar_mds=$IMPDIR/supporting_files/covariates_mds_v4_log2_food_lyco_gemma.txt
covar2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_lyco_gemma.txt


####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_gemma.txt
phenotype=skincarotenoid

covar=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin_gemma.txt
covar_mds_c1=$IMPDIR/supporting_files/covariates_mds_c1_v4_log2_foodcarotenoid_forSkin_gemma.txt
covar_mds_c2=$IMPDIR/supporting_files/covariates_mds_c2_v4_log2_foodcarotenoid_forSkin_gemma.txt
covar_mds=$IMPDIR/supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin_gemma.txt
covar2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin_gemma.txt

################### phenotype: scaled serum carotenoids and Serum carotenoid Species and phenotype=skincarotenoid #######################


###########################################  Model Test ########################################## 
#### Models 
# Model 1 - without covariates
# relatedness matrix calculation
gemma \
-bfile $indir/$name \
-p $PHENO \
-gk 2 \
-o $name.$phenotype.snps.gemma.standardrelatedness

# fit into model
gemma \
-bfile $indir/$name \
-p $PHENO \
-lmm 4 \
-k output/$name.$phenotype.snps.gemma.standardrelatedness.sXX.txt \
-o $name.$phenotype.snps.lmm


# Model 2 - with covariates
# relatedness matrix calculation
gemma \
-bfile $indir/$name \
-p $PHENO \
-gk 2 \
-c $covar \
-o $name.$phenotype.covar.gemma.standardrelatedness

# fit into model
gemma \
-bfile $indir/$name \
-p $PHENO \
-lmm 4 \
-c $covar \
-k output/$name.$phenotype.covar.gemma.standardrelatedness.sXX.txt \
-o $name.$phenotype.covar.lmm


# Model 4 - with covariates and C1
# relatedness matrix calculation
gemma \
-bfile $indir/$name \
-p $PHENO \
-gk 2 \
-c $covar_mds_c1 \
-o $name.$phenotype.covar_mds_c1.gemma.standardrelatedness

# fit into model
gemma \
-bfile $indir/$name \
-p $PHENO \
-lmm 4 \
-c $covar_mds_c1 \
-k output/$name.$phenotype.covar_mds_c1.gemma.standardrelatedness.sXX.txt \
-o $name.$phenotype.covar_mds_c1.lmm


# Model 5 - with covariates and C1-2
# relatedness matrix calculation
gemma \
-bfile $indir/$name \
-p $PHENO \
-gk 2 \
-c $covar_mds_c2 \
-o $name.$phenotype.covar_mds_c2.gemma.standardrelatedness

# fit into model
gemma \
-bfile $indir/$name \
-p $PHENO \
-lmm 4 \
-c $covar_mds_c2 \
-k output/$name.$phenotype.covar_mds_c2.gemma.standardrelatedness.sXX.txt \
-o $name.$phenotype.covar_mds_c2.lmm


# Model 6 - with covariates
# relatedness matrix calculation
gemma \
-bfile $indir/$name \
-p $PHENO \
-gk 2 \
-c $covar_mds \
-o $name.$phenotype.covar_mds.gemma.standardrelatedness

# fit into model
gemma \
-bfile $indir/$name \
-p $PHENO \
-lmm 4 \
-c $covar_mds \
-k output/$name.$phenotype.covar_mds.gemma.standardrelatedness.sXX.txt \
-o $name.$phenotype.covar_mds.lmm


# Model 8
# relatedness matrix calculation
gemma \
-bfile $indir/$name \
-p $PHENO \
-gk 2 \
-c $covar2 \
-o $name.$phenotype.covar2.gemma.standardrelatedness

# fit into model
gemma \
-bfile $indir/$name \
-p $PHENO \
-lmm 4 \
-c $covar2 \
-k output/$name.$phenotype.covar2.gemma.standardrelatedness.sXX.txt \
-o $name.$phenotype.covar2.lmm


###########################################  Model Test ########################################## 
# submit each phenotype association as sbatch: 13_run_imputation_association_$SERVER_$phenotype.sh

# submit as sbatch job
sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_imputation_association_MIS_log2_SerumalphaCarotene_gemma.sh
sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_imputation_association_TOPMed_log2_SerumalphaCarotene_gemma.sh

sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_imputation_association_MIS_log2_SerumTotal_beta_Carotene_gemma.sh
sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_imputation_association_TOPMed_log2_SerumTotal_beta_Carotene_gemma.sh

sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_imputation_association_MIS_log2_Serumcryptoxanthin_gemma.sh
sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_imputation_association_TOPMed_log2_Serumcryptoxanthin_gemma.sh

sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_imputation_association_MIS_log2_Serumlutein_zeaxanthin_gemma.sh
sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_imputation_association_TOPMed_log2_Serumlutein_zeaxanthin_gemma.sh

sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_imputation_association_MIS_log2_SerumTotal_Lycopene_gemma.sh
sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_imputation_association_TOPMed_log2_SerumTotal_Lycopene_gemma.sh

sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_imputation_association_MIS_skincarotenoid_gemma.sh
sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_imputation_association_TOPMed_skincarotenoid_gemma.sh

########################################## 
########################################## 

##################################### phenotype=uptakecarotenoid #####################################
# use residual1 instead of log2_serumcarotenoid to test the association models
# residual1

## formatting phenotype file
for f in $(ls $IMPDIR/supporting_files/phenotype_from_Aim1datafile_*); do
      if awk -F "\t" 'NF==3' "$f"; then
            fName=$(basename $f | cut -d . -f 1)
            echo $fName
            sort -k 2 $f | awk '{print $3}' | tail -n+2 > $IMPDIR/supporting_files/${fName}_gemma.txt
      else
            continue
      fi
done

sort -k 2 $IMPDIR/supporting_files/phenotype_from_residualfile_residual1.txt | awk '{print $3}' | tail -n+2 \
> $IMPDIR/supporting_files/phenotype_from_residualfile_residual1_gemma.txt

PHENO=$IMPDIR/supporting_files/phenotype_from_residualfile_residual1_gemma.txt
phenotype=uptakecarotenoid


# Model Test
# Model 1 - without covariates
# relatedness matrix calculation
gemma \
-bfile $indir/$name \
-p $PHENO \
-gk 2 \
-o $name.$phenotype.snps.gemma.standardrelatedness

# fit into model
gemma \
-bfile $indir/$name \
-p $PHENO \
-lmm 4 \
-k output/$name.$phenotype.snps.gemma.standardrelatedness.sXX.txt \
-o $name.$phenotype.snps.lmm


########################################## 
########################################## 
# plot and get the low p-value SNPs
# write below scripts to 13_run_plot_association_imputation.sh
#!/bin/bash
module load R
Rscript ${PROJECT_DIR}/scripts/13_plot_association_gemma_MIS.R
Rscript ${PROJECT_DIR}/scripts/13_plot_association_gemma_TOPMed.R

# submit as sbatch job
sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_plot_association_imputation_gemma_MIS.sh
sbatch --cpus-per-task=8 --mem=200g --time=36:00:00 ../scripts/13_run_plot_association_imputation_gemma_TOPMed.sh

# update for manuscript in 2024-10
sbatch --cpus-per-task=12 --mem=200g --time=36:00:00 ../scripts/13_run_plot_association_imputation_gemma_MIS.sh
