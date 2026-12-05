#!/bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---
module load GEMMA
module load plink

# 1. input files and paths
IMPDIR=${PROJECT_DIR}/Imputation
cd $IMPDIR

# SNP files
SERVER=MIS

indir=$IMPDIR/plinkout/$SERVER
name=Merged_${SERVER}_Rsq03_SNPClean_SampleClean

WORKDIR=${PROJECT_DIR}

###
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_beta_Carotene_gemma.txt
phenotype=log2_SerumTotal_beta_Carotene

covar=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_food_bcar_gemma.txt
covar_mds_c1=$IMPDIR/supporting_files/covariates_mds_c1_v4_log2_food_bcar_gemma.txt
covar_mds_c2=$IMPDIR/supporting_files/covariates_mds_c2_v4_log2_food_bcar_gemma.txt
covar_mds=$IMPDIR/supporting_files/covariates_mds_v4_log2_food_bcar_gemma.txt
covar2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_bcar_gemma.txt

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

echo $SERVER $phenotype "is DONE!"
