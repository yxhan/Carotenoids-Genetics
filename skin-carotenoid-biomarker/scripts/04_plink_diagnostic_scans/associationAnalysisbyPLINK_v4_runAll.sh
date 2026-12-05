#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---

# this script is adopted from the associationAnalysisbyPLINK_v4.sh and correcponding to the getQCbyPLINK_v4.sh generated files
# the goal of this script is going to run all of the phenotypes and covariates in all of the testing models at the same time with similar output format
# the models are
# 1) SNPs only 
# 2) SNPs + covariates 
# 3) covariates only with "no-snp"
# 4) SNPs + covariates + C1
# 5) SNPs + covariates + C1-2
# 6) SNPs + covariates + C1-3
# 7) covariates C1-3 with "no-snp"
# 8) SNPs + covariates (no race)

# mode and modules
# NOTE: originally run in an interactive HPC session (sinteractive --mem=100g --cpus-per-task=8 --time=2:00:00); request equivalent resources on your system.
module load plink

# directories and paths
WORKDIR=${PROJECT_DIR}
cd $WORKDIR

mkdir PLINK_output_v4_runAll

qcdir=$WORKDIR/PLINK_output_v4
name=CarotenoidsGWAS_SNPClean_SampleClean
outdir=$WORKDIR/PLINK_output_v4_runAll

################################## phenotype: scaled serum carotenoids and Serum carotenoid Species ###################################
#### Model testing: Serum carotenoid Species = [genetic variables] + AGE+ SEX + BMI + RACE_ETHN + food carotenoid species
#### phenotype:     Serum carotenoid Species 
#### covariates:     FID     IID	 AGE	SEX	    BMI	    RACE_ETHN	food carotenoid species
#### covariates_mds: FID     IID     AGE    SEX     BMI     food carotenoid species  C1      C2      C3
####
PHENO=$WORKDIR/supporting_files/phenotype_from_Aim1datafile_log2_serumcarotenoid.txt
phenotype=log2_serumcarotenoid

COVAR=$WORKDIR/supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid.txt
COVAR_MDS=$WORKDIR/supporting_files/covariates_mds_v4_log2_foodcarotenoid.txt
COVAR2=$WORKDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid.txt


####
PHENO=$WORKDIR/supporting_files/phenotype_from_Aim1datafile_log2_SerumalphaCarotene.txt
phenotype=log2_SerumalphaCarotene

COVAR=$WORKDIR/supporting_files/covariates_from_Aim1datafile_log2_food_acar.txt
COVAR_MDS=$WORKDIR/supporting_files/covariates_mds_v4_log2_food_acar.txt
COVAR2=$WORKDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_acar.txt


####
PHENO=$WORKDIR/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_beta_Carotene.txt
phenotype=log2_SerumTotal_beta_Carotene

COVAR=$WORKDIR/supporting_files/covariates_from_Aim1datafile_log2_food_bcar.txt
COVAR_MDS=$WORKDIR/supporting_files/covariates_mds_v4_log2_food_bcar.txt
COVAR2=$WORKDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_bcar.txt


####
PHENO=$WORKDIR/supporting_files/phenotype_from_Aim1datafile_log2_Serumcryptoxanthin.txt
phenotype=log2_Serumcryptoxanthin

COVAR=$WORKDIR/supporting_files/covariates_from_Aim1datafile_log2_food_bcryp.txt
COVAR_MDS=$WORKDIR/supporting_files/covariates_mds_v4_log2_food_bcryp.txt
COVAR2=$WORKDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_bcryp.txt


####
PHENO=$WORKDIR/supporting_files/phenotype_from_Aim1datafile_log2_Serumlutein_zeaxanthin.txt
phenotype=log2_Serumlutein_zeaxanthin

COVAR=$WORKDIR/supporting_files/covariates_from_Aim1datafile_log2_food_lut.txt
COVAR_MDS=$WORKDIR/supporting_files/covariates_mds_v4_log2_food_lut.txt
COVAR2=$WORKDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_lut.txt


####
PHENO=$WORKDIR/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_Lycopene.txt
phenotype=log2_SerumTotal_Lycopene

COVAR=$WORKDIR/supporting_files/covariates_from_Aim1datafile_log2_food_lyco.txt
COVAR_MDS=$WORKDIR/supporting_files/covariates_mds_v4_log2_food_lyco.txt
COVAR2=$WORKDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_lyco.txt


#### Models
# Model 1
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear standard-beta \
--ci 0.95 \
--adjust \
--out $outdir/$name.$phenotype.snps

# Model 2
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR \
--out $outdir/$name.$phenotype.covar

# Model 3
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear no-snp \
--standard-beta \
--ci 0.95 \
--covar $COVAR \
--out $outdir/$name.$phenotype.covar.nosnp

# Model 4
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-7 \
--out $outdir/$name.$phenotype.covar_mds_c1

# Model 5
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-8 \
--out $outdir/$name.$phenotype.covar_mds_c2

# Model 6
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--out $outdir/$name.$phenotype.covar_mds

# Model 7
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear no-snp standard-beta \
--ci 0.95 \
--covar $COVAR_MDS \
--out $outdir/$name.$phenotype.covar_mds.nosnp

# Model 8
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR2 \
--out $outdir/$name.$phenotype.covar2




##################################### phenotype=log2_serumcarotenoid and species #####################################

##################################### phenotype=skincarotenoid #####################################
#### Model testing: Skin carotenoid Score = bmi + log2(food carotenoid) + race-ethn + melanin index + hemoglobin index + [genetic variables]
#### phenotype:     Skin carotenoid
#### covariates:    FID     IID     bmi     log2_foodcarotenoid     race_ethn       dc_mela_index   dc_hemo_index
#### covariates_mds:FID     IID     bmi     log2_foodcarotenoid     dc_mela_index   dc_hemo_index   C1      C2      C3
PHENO=$WORKDIR/supporting_files/phenotype_from_Aim1datafile_skincarotenoid.txt
phenotype=skincarotenoid

COVAR=$WORKDIR/supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin.txt
COVAR_MDS=$WORKDIR/supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin.txt
COVAR2=$WORKDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin.txt


#### Models
# Model 1
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear standard-beta \
--ci 0.95 \
--adjust \
--out $outdir/$name.$phenotype.snps

# Model 2
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR \
--out $outdir/$name.$phenotype.covar

# Model 3
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear no-snp \
--standard-beta \
--ci 0.95 \
--covar $COVAR \
--out $outdir/$name.$phenotype.covar.nosnp

# Model 4
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-7 \
--out $outdir/$name.$phenotype.covar_mds_c1

# Model 5
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-8 \
--out $outdir/$name.$phenotype.covar_mds_c2

# Model 6
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--out $outdir/$name.$phenotype.covar_mds

# Model 7
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear no-snp standard-beta \
--ci 0.95 \
--covar $COVAR_MDS \
--out $outdir/$name.$phenotype.covar_mds.nosnp

# Model 8
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR2 \
--out $outdir/$name.$phenotype.covar2


##################################### phenotype=skincarotenoid #####################################

##################################### phenotype=uptakecarotenoid #####################################
# use residual1 instead of log2_serumcarotenoid to test the association models
# residual1
PHENO=$WORKDIR/supporting_files/phenotype_from_residualfile_residual1.txt
phenotype=uptakecarotenoid

# Model 1
plink \
--bfile $qcdir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--out $outdir/$name.$phenotype.snps


# copy to local for plotting
