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
# NOTE: originally run in an interactive HPC session (sinteractive --mem=100g --cpus-per-task=8 --time=2:00:00); request equivalent resources on your system.
module load plink/1.9.0-beta4.4

# 1. input files and paths
WORKDIR=${PROJECT_DIR}

IMPDIR=${PROJECT_DIR}/Imputation
cd $IMPDIR

# SNP files
SERVER=MIS

# SERVER=TOPMed

indir=$IMPDIR/plinkout/$SERVER
name=Merged_${SERVER}_Rsq03_SNPClean_SampleClean


########################################## formatting pheno and covariates files ##############################################
## phenotype and covariate files, reformat to FID/IID to match with the imputed file (similar FID and IID)
## formatting phenotype file
for f in $(ls $WORKDIR/supporting_files/phenotype_from_Aim1datafile_*); do
      if awk -F "\t" 'NF==3' "$f"; then
            fName=$(basename $f | cut -d . -f 1)
            echo $fName
            awk -v OFS='\t' '{print $2, $2, $3}' $f | sed -e '1s/IID/FID/' > $IMPDIR/supporting_files/$fName.txt
      else
            continue
      fi
done

## formatting covariates files: add intercept, remove FID and IID, remove column names
## ls $WORKDIR/supporting_files/covariates*log2_*
for c in $(ls $WORKDIR/supporting_files/covariates_from_Aim1datafile_log2_*); do
    if awk -F "\t" 'NF>7' $c; then
        cName=$(basename $c | cut -d . -f 1)
        echo $cName
        awk -v OFS='\t' '{print $2, $2, $3, $4, $5, $6, $7}' $c | sed -e '1s/IID/FID/' > $IMPDIR/supporting_files/$cName.txt
    else
        continue
    fi
done

##
for c in $(ls $WORKDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_*); do
    if awk -F "\t" 'NF>6' $c; then
        cName=$(basename $c | cut -d . -f 1)
        echo $cName
        awk -v OFS='\t' '{print $2, $2, $3, $4, $5, $6}' $c | sed -e '1s/IID/FID/' > $IMPDIR/supporting_files/$cName.txt
    else
        continue
    fi
done

##
for c in $(ls $WORKDIR/supporting_files/covariates_mds_v4_log2_*); do
    if awk -F "\t" 'NF>8' $c; then
        cName=$(basename $c | cut -d . -f 1)
        echo $cName
        awk -v OFS='\t' '{print $2, $2, $3, $4, $5, $6, $7, $8, $9}' $c | sed -e '1s/IID/FID/' > $IMPDIR/supporting_files/$cName.txt
    else
        continue
    fi
done
########################################## formatting pheno and covariates files ########################################################


################################## phenotype: scaled serum carotenoids and Serum carotenoid Species ###################################
#### Model testing: Serum carotenoid Species = [genetic variables] + AGE+ SEX + BMI + RACE_ETHN + food carotenoid species
#### phenotype:     Serum carotenoid Species 
#### covariates:     FID     IID	 AGE	SEX	    BMI	    RACE_ETHN	food carotenoid species
#### covariates_mds: FID     IID     AGE    SEX     BMI     food carotenoid species  C1      C2      C3
####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_serumcarotenoid.txt
phenotype=log2_serumcarotenoid

COVAR=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid.txt
COVAR_MDS=$IMPDIR/supporting_files/covariates_mds_v4_log2_foodcarotenoid.txt
COVAR2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid.txt

# Model 4
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-6 \
--out $indir/$name.$phenotype.covar_mds_c1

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
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_SerumalphaCarotene.txt
phenotype=log2_SerumalphaCarotene

COVAR=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_food_acar.txt
COVAR_MDS=$IMPDIR/supporting_files/covariates_mds_v4_log2_food_acar.txt
COVAR2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_acar.txt

# Model 4
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-6 \
--out $indir/$name.$phenotype.covar_mds_c1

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
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_beta_Carotene.txt
phenotype=log2_SerumTotal_beta_Carotene

COVAR=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_food_bcar.txt
COVAR_MDS=$IMPDIR/supporting_files/covariates_mds_v4_log2_food_bcar.txt
COVAR2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_bcar.txt

# Model 4
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-6 \
--out $indir/$name.$phenotype.covar_mds_c1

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
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_Serumcryptoxanthin.txt
phenotype=log2_Serumcryptoxanthin

COVAR=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_food_bcryp.txt
COVAR_MDS=$IMPDIR/supporting_files/covariates_mds_v4_log2_food_bcryp.txt
COVAR2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_bcryp.txt

# Model 4
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-6 \
--out $indir/$name.$phenotype.covar_mds_c1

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
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_Serumlutein_zeaxanthin.txt
phenotype=log2_Serumlutein_zeaxanthin

COVAR=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_food_lut.txt
COVAR_MDS=$IMPDIR/supporting_files/covariates_mds_v4_log2_food_lut.txt
COVAR2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_lut.txt

# Model 4
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-6 \
--out $indir/$name.$phenotype.covar_mds_c1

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
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_Lycopene.txt
phenotype=log2_SerumTotal_Lycopene

COVAR=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_food_lyco.txt
COVAR_MDS=$IMPDIR/supporting_files/covariates_mds_v4_log2_food_lyco.txt
COVAR2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_food_lyco.txt

# Model 4
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-6 \
--out $indir/$name.$phenotype.covar_mds_c1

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
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_skincarotenoid.txt
phenotype=skincarotenoid

COVAR=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin.txt
COVAR_MDS=$IMPDIR/supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin.txt
COVAR2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin.txt

# Model 4
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-6 \
--out $indir/$name.$phenotype.covar_mds_c1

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
# Model 1
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--out $indir/$name.$phenotype.snps

# Model 2
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR \
--out $indir/$name.$phenotype.covar

# Model 3
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear no-snp \
--standard-beta \
--ci 0.95 \
--covar $COVAR \
--out $indir/$name.$phenotype.covar.nosnp

# Model 4
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-6 \
--out $indir/$name.$phenotype.covar_mds_c1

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

# Model 6
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--out $indir/$name.$phenotype.covar_mds

# Model 7
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear no-snp standard-beta \
--ci 0.95 \
--covar $COVAR_MDS \
--out $indir/$name.$phenotype.covar_mds.nosnp

# Model 8
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR2 \
--out $indir/$name.$phenotype.covar2

################################## Models ###################################

##################################### phenotype=uptakecarotenoid #####################################
# use residual1 instead of log2_serumcarotenoid to test the association models
# residual1
PHENO=$IMPDIR/supporting_files/phenotype_from_residualfile_residual1.txt
phenotype=uptakecarotenoid

# Model test
# Model 1
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--out $indir/$name.$phenotype.snps
##################################### phenotype=uptakecarotenoid #####################################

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
