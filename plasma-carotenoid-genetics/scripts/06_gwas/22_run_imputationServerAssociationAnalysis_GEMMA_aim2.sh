#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---
module load GEMMA
module load plink/1.9.0-beta4.4

# 1. input files and paths
IMPDIR=${PROJECT_DIR}/Imputation
IMPDIR2=${PROJECT_DIR}/Imputation_aim2
cd $IMPDIR2

# SNP files
SERVER=MIS
indir=$IMPDIR2/plinkout/$SERVER
name=Merged_A2_${SERVER}_Rsq03_SNPClean_SampleClean

WORKDIR=${PROJECT_DIR}

####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_log2_serumcarotenoid_gemma.txt
phenotype=log2_serumcarotenoid

covar=$IMPDIR2/supporting_files/covariates_Aim2only_log2_foodcarotenoid_gemma.txt
covar_mds_c1=$IMPDIR2/supporting_files/covariates_Aim2only_c1_mds_log2_foodcarotenoid_gemma.txt
covar_mds_c2=$IMPDIR2/supporting_files/covariates_Aim2only_c2_mds_log2_foodcarotenoid_gemma.txt
covar_mds=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_foodcarotenoid_gemma.txt
covar2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_foodcarotenoid_gemma.txt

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


###
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_log2_SerumalphaCarotene_gemma.txt
phenotype=log2_SerumalphaCarotene

covar=$IMPDIR2/supporting_files/covariates_Aim2only_log2_food_acar_gemma.txt
covar_mds_c1=$IMPDIR2/supporting_files/covariates_Aim2only_c1_mds_log2_food_acar_gemma.txt
covar_mds_c2=$IMPDIR2/supporting_files/covariates_Aim2only_c2_mds_log2_food_acar_gemma.txt
covar_mds=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_food_acar_gemma.txt
covar2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_food_acar_gemma.txt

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


####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_log2_SerumTotal_beta_Carotene_gemma.txt
phenotype=log2_SerumTotal_beta_Carotene

covar=$IMPDIR2/supporting_files/covariates_Aim2only_log2_food_bcar_gemma.txt
covar_mds_c1=$IMPDIR2/supporting_files/covariates_Aim2only_c1_mds_log2_food_bcar_gemma.txt
covar_mds_c2=$IMPDIR2/supporting_files/covariates_Aim2only_c2_mds_log2_food_bcar_gemma.txt
covar_mds=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_food_bcar_gemma.txt
covar2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_food_bcar_gemma.txt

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


####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_log2_Serumcryptoxanthin_gemma.txt
phenotype=log2_Serumcryptoxanthin

covar=$IMPDIR2/supporting_files/covariates_Aim2only_log2_food_bcryp_gemma.txt
covar_mds_c1=$IMPDIR2/supporting_files/covariates_Aim2only_c1_mds_log2_food_bcryp_gemma.txt
covar_mds_c2=$IMPDIR2/supporting_files/covariates_Aim2only_c2_mds_log2_food_bcryp_gemma.txt
covar_mds=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_food_bcryp_gemma.txt
covar2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_food_bcryp_gemma.txt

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


####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_log2_Serumlutein_zeaxanthin_gemma.txt
phenotype=log2_Serumlutein_zeaxanthin

covar=$IMPDIR2/supporting_files/covariates_Aim2only_log2_food_lut_gemma.txt
covar_mds_c1=$IMPDIR2/supporting_files/covariates_Aim2only_c1_mds_log2_food_lut_gemma.txt
covar_mds_c2=$IMPDIR2/supporting_files/covariates_Aim2only_c2_mds_log2_food_lut_gemma.txt
covar_mds=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_food_lut_gemma.txt
covar2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_food_lut_gemma.txt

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


####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_log2_SerumTotal_Lycopene_gemma.txt
phenotype=log2_SerumTotal_Lycopene

covar=$IMPDIR2/supporting_files/covariates_Aim2only_log2_food_lyco_gemma.txt
covar_mds_c1=$IMPDIR2/supporting_files/covariates_Aim2only_c1_mds_log2_food_lyco_gemma.txt
covar_mds_c2=$IMPDIR2/supporting_files/covariates_Aim2only_c2_mds_log2_food_lyco_gemma.txt
covar_mds=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_food_lyco_gemma.txt
covar2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_food_lyco_gemma.txt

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


####
PHENO=$IMPDIR2/supporting_files/phenotype_Aim2only_skincarotenoid_gemma.txt
phenotype=skincarotenoid

covar=$IMPDIR2/supporting_files/covariates_Aim2only_log2_foodcarotenoid_forSkin_gemma.txt
covar_mds_c1=$IMPDIR2/supporting_files/covariates_Aim2only_c1_mds_log2_foodcarotenoid_forSkin_gemma.txt
covar_mds_c2=$IMPDIR2/supporting_files/covariates_Aim2only_c2_mds_log2_foodcarotenoid_forSkin_gemma.txt
covar_mds=$IMPDIR2/supporting_files/covariates_Aim2only_mds_log2_foodcarotenoid_forSkin_gemma.txt
covar2=$IMPDIR2/supporting_files/covariates_Aim2only_noRACE_log2_foodcarotenoid_forSkin_gemma.txt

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

