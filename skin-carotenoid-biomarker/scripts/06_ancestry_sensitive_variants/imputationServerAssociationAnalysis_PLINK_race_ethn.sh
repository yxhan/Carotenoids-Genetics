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

SERVER=TOPMed

indir=$IMPDIR/plinkout/$SERVER
name=Merged_${SERVER}_Rsq03_SNPClean_SampleClean

mkdir $IMPDIR/plinkout/${SERVER}_race
outdir=$IMPDIR/plinkout/${SERVER}_race


########################################## formatting pheno and covariates files ##############################################
## phenotype and covariate files, reformat to FID/IID to match with the imputed file (similar FID and IID)
## formatting phenotype file
for f in $(ls $WORKDIR/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn*); do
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
for c in $(ls $WORKDIR/supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin_race_ethn*); do
    if awk -F "\t" 'NF>7' $c; then
        cName=$(basename $c | cut -d . -f 1)
        echo $cName
        awk -v OFS='\t' '{print $2, $2, $3, $4, $5, $6, $7}' $c | sed -e '1s/IID/FID/' > $IMPDIR/supporting_files/$cName.txt
    else
        continue
    fi
done

##
for c in $(ls $WORKDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin_race_ethn*); do
    if awk -F "\t" 'NF>6' $c; then
        cName=$(basename $c | cut -d . -f 1)
        echo $cName
        awk -v OFS='\t' '{print $2, $2, $3, $4, $5, $6}' $c | sed -e '1s/IID/FID/' > $IMPDIR/supporting_files/$cName.txt
    else
        continue
    fi
done

##
for c in $(ls $WORKDIR/supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin_race_ethn*); do
    if awk -F "\t" 'NF>8' $c; then
        cName=$(basename $c | cut -d . -f 1)
        echo $cName
        awk -v OFS='\t' '{print $2, $2, $3, $4, $5, $6, $7, $8, $9}' $c | sed -e '1s/IID/FID/' > $IMPDIR/supporting_files/$cName.txt
    else
        continue
    fi
done
########################################## formatting pheno and covariates files ########################################################

####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn1.txt
phenotype=skincarotenoid
race=race_ethn1

COVAR=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin_race_ethn1.txt
COVAR_MDS=$IMPDIR/supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin_race_ethn1.txt
COVAR2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin_race_ethn1.txt

####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn2.txt
phenotype=skincarotenoid
race=race_ethn2

COVAR=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin_race_ethn2.txt
COVAR_MDS=$IMPDIR/supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin_race_ethn2.txt
COVAR2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin_race_ethn2.txt

####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn3.txt
phenotype=skincarotenoid
race=race_ethn3

COVAR=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin_race_ethn3.txt
COVAR_MDS=$IMPDIR/supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin_race_ethn3.txt
COVAR2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin_race_ethn3.txt

####
PHENO=$IMPDIR/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn4.txt
phenotype=skincarotenoid
race=race_ethn4

COVAR=$IMPDIR/supporting_files/covariates_from_Aim1datafile_log2_foodcarotenoid_forSkin_race_ethn4.txt
COVAR_MDS=$IMPDIR/supporting_files/covariates_mds_v4_log2_foodcarotenoid_forSkin_race_ethn4.txt
COVAR2=$IMPDIR/supporting_files/covariates_from_Aim1datafile_noRACE_log2_foodcarotenoid_forSkin_race_ethn4.txt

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
--out $outdir/$name.$phenotype.$race.snps

# Model 2
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR \
--out $outdir/$name.$phenotype.$race.covar

# Model 3
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear no-snp \
--standard-beta \
--ci 0.95 \
--covar $COVAR \
--out $outdir/$name.$phenotype.$race.covar.nosnp

# Model 4
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-7 \
--out $outdir/$name.$phenotype.$race.covar_mds_c1

# Model 5
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--parameters 1-8 \
--out $outdir/$name.$phenotype.$race.covar_mds_c2

# Model 6
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR_MDS \
--out $outdir/$name.$phenotype.$race.covar_mds

# Model 7
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear no-snp standard-beta \
--ci 0.95 \
--covar $COVAR_MDS \
--out $outdir/$name.$phenotype.$race.covar_mds.nosnp

# Model 8
plink \
--bfile $indir/$name \
--pheno $PHENO \
--allow-no-sex \
--linear standard-beta \
--ci 0.95 \
--adjust \
--covar $COVAR2 \
--out $outdir/$name.$phenotype.$race.covar2

##### concatenate *sig files into one for significant SNPs analysis
awk 'BEGIN{OFS=","} {print FILENAME,$0}' ./plinkout/MIS_race/*PLINK.sig.txt > Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn.PLINK.sig
awk 'BEGIN{OFS=","} {print FILENAME,$0}' ./plinkout/TOPMed_race/*PLINK.sig.txt > Merged_TOPMed_Rsq03_SNPClean_SampleClean.race_ethn.PLINK.sig
awk 'BEGIN{OFS=","} {print FILENAME,$0}' ./output/*MIS*race_ethn*GEMMA.sig.txt > Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn.GEMMA.sig
awk 'BEGIN{OFS=","} {print FILENAME,$0}' ./output/*TOPMed*race_ethn*GEMMA.sig.txt > Merged_TOPMed_Rsq03_SNPClean_SampleClean.race_ethn.GEMMA.sig 

grep "Genomic inflation" ./plinkout/MIS_race/*log > Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn.PLINK.gif
grep "Genomic inflation" ./plinkout/TOPMed_race/*log > Merged_TOPMed_Rsq03_SNPClean_SampleClean.race_ethn.PLINK.gif
awk 'BEGIN{OFS=","} {print FILENAME,$0}' ./output/*MIS*race_ethn*GEMMA.gif.txt > Merged_MIS_Rsq03_SNPClean_SampleClean.race_ethn.GEMMA.gif
awk 'BEGIN{OFS=","} {print FILENAME,$0}' ./output/*TOPMed*race_ethn*GEMMA.gif.txt > Merged_TOPMed_Rsq03_SNPClean_SampleClean.race_ethn.GEMMA.gif

