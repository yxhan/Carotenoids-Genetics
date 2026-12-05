#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---

# METAL wiki: https://genome.sph.umich.edu/wiki/METAL_Documentation
# HPC METAL: https://hpc.nih.gov/apps/metal.html
# METAL GitHub: https://github.com/statgen/METAL
# mode and modules
# NOTE: originally run in an interactive HPC session (sinteractive --mem=100g --cpus-per-task=8 --time=12:00:00); request equivalent resources on your system.

module load metal #Loading metal  2020-05-05

WORKDIR=${PROJECT_DIR}
cd $WORKDIR
mkdir MetaAnalysis
cd MetaAnalysis
# example folder: /usr/local/apps/metal/2020-05-05/examples/OriginalExamples/
cp -r /usr/local/apps/metal/2020-05-05/examples/* .

#### meta analysis on aim1 and aim2Only data
mkdir aim1_aim2Only

# input files:
# PLINK 
# ${PROJECT_DIR}/Imputation/plinkout/MIS/*covar_mds_c2.sig5x10e-4*
ls -l ${PROJECT_DIR}/Imputation/plinkout/MIS/*covar_mds_c2.assoc.linear.add
ls -l ${PROJECT_DIR}/Imputation_aim2/plinkout/MIS/*covar_mds_c2.assoc.linear.add

# test run METALscript.txt
metal < ../scripts/METALscript.txt
metal < ../scripts/METALanalysis_aim1_aim2Only_PLINK.txt

# get the "TEST == ADD" rows only
for i in $(ls ${PROJECT_DIR}/Imputation/plinkout/MIS/*covar_mds_c2.assoc.linear); do 
SAMPLEID=$(echo $i | rev | cut -d . -f 1- | rev)
echo $SAMPLEID
head -n 1 $i > $SAMPLEID.add
awk '$5 == "ADD"' $i >> $SAMPLEID.add
done

for i in $(ls ${PROJECT_DIR}/Imputation_aim2/plinkout/MIS/*covar_mds_c2.assoc.linear); do 
SAMPLEID=$(echo $i | rev | cut -d . -f 1- | rev)
echo $SAMPLEID
head -n 1 $i > $SAMPLEID.add
awk '$5 == "ADD"' $i >> $SAMPLEID.add
done

# write script to process multiple files at once
for i in $(ls ${PROJECT_DIR}/Imputation/plinkout/MIS/*covar_mds_c2.assoc.linear.add); do
pheno=$(basename $i | cut -d . -f 2)
echo " #THIS SCRIPT EXECUTES AN ANALYSIS OF TWO STUDIES - aim1 and aim2Only - PLINK
# UNCOMMENT THE NEXT LINE TO ENABLE GenomicControl CORRECTION
GENOMICCONTROL ON

# === DESCRIBE AND PROCESS THE FIRST INPUT FILE ===
MARKER SNP
WEIGHT NMISS
EFFECT BETA
STDERR SE
PVALUE P
PROCESS $i

# === THE SECOND INPUT FILE HAS THE SAME FORMAT AND CAN BE PROCESSED IMMEDIATELY ===
MARKER SNP
WEIGHT NMISS
EFFECT BETA
STDERR SE
PVALUE P

PROCESS 

# === CARRY OUT AN INTERIM ANALYSIS OF THE FIRST FOUR FILES ===
OUTFILE MetaAnalysis_MIS_PLINK_covar_mds_c2_aim1_aim2Only_ .tbl

VERBOSE ON
ANALYZE
" > ../scripts/40_METALanalysis_aim1_aim2Only_PLINK_${pheno}.txt
done
# then add the "ls -l ${PROJECT_DIR}/Imputation_aim2/plinkout/MIS/*covar_mds_c2.assoc.linear.add" into the script and modify the OUTFILE by nano ../scripts/40_METALanalysis_aim1_aim2Only_PLINK.txt 
# this isn't work, METAL will do the metal-analysis in a combining-all-the-above way

ls ${PROJECT_DIR}/Imputation_aim2/plinkout/MIS/*covar_mds_c2.assoc.linear.add
# write the following into ../scripts/40_run_METAL.swarm
metal < ${PROJECT_DIR}/scripts/40_METALanalysis_aim1_aim2Only_PLINK_log2_SerumalphaCarotene.txt
metal < ${PROJECT_DIR}/scripts/40_METALanalysis_aim1_aim2Only_PLINK_log2_serumcarotenoid.txt
metal < ${PROJECT_DIR}/scripts/40_METALanalysis_aim1_aim2Only_PLINK_log2_Serumcryptoxanthin.txt
metal < ${PROJECT_DIR}/scripts/40_METALanalysis_aim1_aim2Only_PLINK_log2_Serumlutein_zeaxanthin.txt
metal < ${PROJECT_DIR}/scripts/40_METALanalysis_aim1_aim2Only_PLINK_log2_SerumTotal_beta_Carotene.txt
metal < ${PROJECT_DIR}/scripts/40_METALanalysis_aim1_aim2Only_PLINK_log2_SerumTotal_Lycopene.txt
metal < ${PROJECT_DIR}/scripts/40_METALanalysis_aim1_aim2Only_PLINK_skincarotenoid.txt

swarm --file ../scripts/40_run_METAL.swarm --gb-per-process 32 -t 8 --verbose 1 --time 8:00:00 

########################################### GEMMA aim1 and GEMMA aim2Only
${PROJECT_DIR}/Imputation/output/*MIS*covar2.sig5x10e-4.GEMMA.txt
ls -l ${PROJECT_DIR}/Imputation/output/*MIS*covar2*lmm.assoc.txt
ls -l ${PROJECT_DIR}/Imputation_aim2/output/*covar2.lmm.assoc.txt

# test run METALscript.txt
metal < ../scripts/METALanalysis_aim1_aim2Only_GEMMA.txt

# sort tbl files by pval
for i in $(ls ${PROJECT_DIR}/MetaAnalysis/aim1_aim2Only/*GEMMA*tbl); do 
SAMPLEID=$(echo $i | rev | cut -d . -f 2- | rev)
echo $SAMPLEID
sort -t$'\t' -k6n $i > $SAMPLEID.sorted.txt
done

# sort tbl files by pval
for i in $(ls ${PROJECT_DIR}/MetaAnalysis/aim1_aim2Only/*PLINK*tbl); do 
SAMPLEID=$(echo $i | rev | cut -d . -f 2- | rev)
echo $SAMPLEID
sort -t$'\t' -k6n $i > $SAMPLEID.sorted.txt
done

##### write script to process multiple files at once
for i in $(ls ${PROJECT_DIR}/Imputation/output/*MIS*covar2*lmm.assoc.txt); do
pheno=$(basename $i | cut -d . -f 2)
echo " #THIS SCRIPT EXECUTES AN ANALYSIS OF TWO STUDIES - aim1 and aim2Only - PLINK
# UNCOMMENT THE NEXT LINE TO ENABLE GenomicControl CORRECTION
GENOMICCONTROL ON

# === DESCRIBE AND PROCESS THE FIRST INPUT FILE ===
MARKER rs
DEFAULTWEIGHT 207
ALLELE allele1 allele0
EFFECT beta
STDERR se
PVALUE p_lrt

PROCESS $i

# === THE SECOND INPUT FILE HAS THE SAME FORMAT AND CAN BE PROCESSED IMMEDIATELY ===
MARKER rs
DEFAULTWEIGHT 113
ALLELE allele1 allele0
EFFECT beta
STDERR se
PVALUE p_lrt

PROCESS 

# === CARRY OUT AN INTERIM ANALYSIS OF THE FIRST FOUR FILES ===
OUTFILE MetaAnalysis_MIS_GEMMA_covar2_aim1_aim2Only_ .tbl

VERBOSE ON
ANALYZE
" > ../scripts/41_METALanalysis_aim1_aim2Only_GEMMA_${pheno}.txt
done

# nano
ls ${PROJECT_DIR}/Imputation_aim2/output/*covar2.lmm.assoc.txt

# write the following into ../scripts/41_run_METAL.swarm
metal < ${PROJECT_DIR}/scripts/41_METALanalysis_aim1_aim2Only_GEMMA_log2_SerumalphaCarotene.txt
metal < ${PROJECT_DIR}/scripts/41_METALanalysis_aim1_aim2Only_GEMMA_log2_serumcarotenoid.txt
metal < ${PROJECT_DIR}/scripts/41_METALanalysis_aim1_aim2Only_GEMMA_log2_Serumcryptoxanthin.txt
metal < ${PROJECT_DIR}/scripts/41_METALanalysis_aim1_aim2Only_GEMMA_log2_Serumlutein_zeaxanthin.txt
metal < ${PROJECT_DIR}/scripts/41_METALanalysis_aim1_aim2Only_GEMMA_log2_SerumTotal_beta_Carotene.txt
metal < ${PROJECT_DIR}/scripts/41_METALanalysis_aim1_aim2Only_GEMMA_log2_SerumTotal_Lycopene.txt
metal < ${PROJECT_DIR}/scripts/41_METALanalysis_aim1_aim2Only_GEMMA_skincarotenoid.txt

swarm --file ../scripts/41_run_METAL.swarm --gb-per-process 32 -t 8 --verbose 1 --time 8:00:00 


# Merge the meta-analysis result with the two input files
# run the Merge_meta_association.R and get the *merge12.txt files for GEMMA and PLINK results



##################################################################################################################################################################################
# meta analysis on aim1 and aim2Delta data
mkdir aim1_aim2Delta

# input files:
# PLINK 
# ${PROJECT_DIR}/Imputation/plinkout/MIS/*covar_mds_c2.sig5x10e-4*
ls -l ${PROJECT_DIR}/Imputation/plinkout/MIS/*covar_mds_c2.assoc.linear.add
# aim2Delta files prepared from 20_parse_data_aim2.R
ls -l ${PROJECT_DIR}/Imputation_aim2/coefficients_summary*PLINK_SNP.txt

${PROJECT_DIR}/Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_PLINK_SNP.txt
${PROJECT_DIR}/Imputation_aim2/coefficients_summary_log2_beta_Cryptoxanthin_6_0_PLINK_SNP.txt
${PROJECT_DIR}/Imputation_aim2/coefficients_summary_log2_Serumlutein_zeaxanthin_6_0_PLINK_SNP.txt
${PROJECT_DIR}/Imputation_aim2/coefficients_summary_log2_Total_beta_Carotene_6_0_PLINK_SNP.txt
${PROJECT_DIR}/Imputation_aim2/coefficients_summary_log2_Total_Lycopene_6_0_PLINK_SNP.txt
${PROJECT_DIR}/Imputation_aim2/coefficients_summary_log2_Total_serumCarotenoid_6_0_PLINK_SNP.txt
${PROJECT_DIR}/Imputation_aim2/coefficients_summary_dc2_avg_vm_6_0_PLINK_SNP.txt

# write script to process multiple files at once
for i in $(ls ${PROJECT_DIR}/Imputation/plinkout/MIS/*covar_mds_c2.assoc.linear.add); do
pheno=$(basename $i | cut -d . -f 2)
echo " #THIS SCRIPT EXECUTES AN ANALYSIS OF TWO STUDIES - aim1 and aim2Delta - PLINK
# UNCOMMENT THE NEXT LINE TO ENABLE GenomicControl CORRECTION
GENOMICCONTROL ON

# === DESCRIBE AND PROCESS THE FIRST INPUT FILE ===
MARKER SNP
DEFAULTWEIGHT 207
WEIGHT NMISS
EFFECT BETA
STDERR SE
PVALUE P
PROCESS $i

# === THE SECOND INPUT FILE HAS THE SAME FORMAT AND CAN BE PROCESSED IMMEDIATELY ===
MARKER SNP
DEFAULTWEIGHT 155
EFFECT Estimate
STDERR Std_Error
PVALUE P_Value

PROCESS 

# === CARRY OUT AN INTERIM ANALYSIS OF THE FIRST FOUR FILES ===
OUTFILE MetaAnalysis_MIS_PLINK_covar_mds_c2_aim1_aim2Delta_${pheno}_ .tbl

VERBOSE ON
ANALYZE
" > ../scripts/42_METALanalysis_aim1_aim2Delta_PLINK_${pheno}.txt
done
# then add the "ls -l ${PROJECT_DIR}/Imputation_aim2/plinkout/MIS/*covar_mds_c2.assoc.linear.add" into the script and modify the OUTFILE by nano ../scripts/40_METALanalysis_aim1_aim2Only_PLINK.txt 
# this isn't work, METAL will do the metal-analysis in a combining-all-the-above way

ls ${PROJECT_DIR}/Imputation_aim2/plinkout/MIS/*covar_mds_c2.assoc.linear.add
# write the following into ../scripts/42_run_METAL_Delta.swarm
metal < ${PROJECT_DIR}/scripts/42_METALanalysis_aim1_aim2Delta_PLINK_log2_SerumalphaCarotene.txt
metal < ${PROJECT_DIR}/scripts/42_METALanalysis_aim1_aim2Delta_PLINK_log2_serumcarotenoid.txt
metal < ${PROJECT_DIR}/scripts/42_METALanalysis_aim1_aim2Delta_PLINK_log2_Serumcryptoxanthin.txt
metal < ${PROJECT_DIR}/scripts/42_METALanalysis_aim1_aim2Delta_PLINK_log2_Serumlutein_zeaxanthin.txt
metal < ${PROJECT_DIR}/scripts/42_METALanalysis_aim1_aim2Delta_PLINK_log2_SerumTotal_beta_Carotene.txt
metal < ${PROJECT_DIR}/scripts/42_METALanalysis_aim1_aim2Delta_PLINK_log2_SerumTotal_Lycopene.txt
metal < ${PROJECT_DIR}/scripts/42_METALanalysis_aim1_aim2Delta_PLINK_skincarotenoid.txt

swarm --file ../../scripts/42_run_METAL_Delta.swarm --gb-per-process 32 -t 8 --verbose 1 --time 8:00:00 

## GEMMA
${PROJECT_DIR}/Imputation/output/*MIS*covar2.sig5x10e-4.GEMMA.txt
ls -l ${PROJECT_DIR}/Imputation/output/*MIS*covar2*lmm.assoc.txt
# aim2Delta files prepared from 20_parse_data_aim2.R
ls -l ${PROJECT_DIR}/Imputation_aim2/coefficients_summary*PLINK_SNP.txt


##### write script to process multiple files at once
for i in $(ls ${PROJECT_DIR}/Imputation/output/*MIS*covar2*lmm.assoc.txt); do
pheno=$(basename $i | cut -d . -f 2)
echo " #THIS SCRIPT EXECUTES AN ANALYSIS OF TWO STUDIES - aim1 and aim2Delta - GEMMA
# UNCOMMENT THE NEXT LINE TO ENABLE GenomicControl CORRECTION
GENOMICCONTROL ON

# === DESCRIBE AND PROCESS THE FIRST INPUT FILE ===
MARKER rs
DEFAULTWEIGHT 207
ALLELE allele1 allele0
EFFECT beta
STDERR se
PVALUE p_lrt

PROCESS $i

# === THE SECOND INPUT FILE HAS THE SAME FORMAT AND CAN BE PROCESSED IMMEDIATELY ===
MARKER SNP
DEFAULTWEIGHT 155
ALLELE allele1 allele0
EFFECT Estimate
STDERR Std_Error
PVALUE P_Value

PROCESS 

# === CARRY OUT AN INTERIM ANALYSIS OF THE FIRST FOUR FILES ===
OUTFILE MetaAnalysis_MIS_GEMMA_covar2_aim1_aim2Delta_${pheno}_ .tbl

VERBOSE ON
ANALYZE
" > ../scripts/43_METALanalysis_aim1_aim2Delta_GEMMA_${pheno}.txt
done

# nano
ls ${PROJECT_DIR}/Imputation_aim2/coefficients_summary*PLINK_SNP.txt

# write the following into ../scripts/43_run_METAL_Delta.swarm

metal < ${PROJECT_DIR}/scripts/43_METALanalysis_aim1_aim2Delta_GEMMA_log2_SerumalphaCarotene.txt
metal < ${PROJECT_DIR}/scripts/43_METALanalysis_aim1_aim2Delta_GEMMA_log2_serumcarotenoid.txt
metal < ${PROJECT_DIR}/scripts/43_METALanalysis_aim1_aim2Delta_GEMMA_log2_Serumcryptoxanthin.txt
metal < ${PROJECT_DIR}/scripts/43_METALanalysis_aim1_aim2Delta_GEMMA_log2_Serumlutein_zeaxanthin.txt
metal < ${PROJECT_DIR}/scripts/43_METALanalysis_aim1_aim2Delta_GEMMA_log2_SerumTotal_beta_Carotene.txt
metal < ${PROJECT_DIR}/scripts/43_METALanalysis_aim1_aim2Delta_GEMMA_log2_SerumTotal_Lycopene.txt
metal < ${PROJECT_DIR}/scripts/43_METALanalysis_aim1_aim2Delta_GEMMA_skincarotenoid.txt

swarm --file ../../scripts/43_run_METAL_Delta.swarm --gb-per-process 32 -t 8 --verbose 1 --time 8:00:00 


# Merge the meta-analysis result with the two input files
# run the Merge_meta_association.R and get the *merge12.txt files for GEMMA and PLINK results





##################################################################################################################################################################################
# meta analysis on GEMMA aim1 and GEMMA aim2Delta data

## GEMMA
# ${PROJECT_DIR}/Imputation/output/*MIS*covar2.sig5x10e-4.GEMMA.txt
ls -l ${PROJECT_DIR}/Imputation/output/*MIS*covar2*lmm.assoc.txt
# aim2Delta files prepared from 20_parse_data_aim2.R
# ls -l ${PROJECT_DIR}/Imputation_aim2/coefficients_summary*PLINK_SNP.txt
ls -l ${PROJECT_DIR}/Imputation_aim2/coefficients_summary*GEMMA_SNP.txt

##### write script to process multiple files at once
for i in $(ls ${PROJECT_DIR}/Imputation/output/*MIS*covar2*lmm.assoc.txt); do
pheno=$(basename $i | cut -d . -f 2)
echo " #THIS SCRIPT EXECUTES AN ANALYSIS OF TWO STUDIES - aim1 and aim2Delta - GEMMA
# UNCOMMENT THE NEXT LINE TO ENABLE GenomicControl CORRECTION
GENOMICCONTROL ON

# === DESCRIBE AND PROCESS THE FIRST INPUT FILE ===
MARKER rs
DEFAULTWEIGHT 207
ALLELE allele1 allele0
EFFECT beta
STDERR se
PVALUE p_lrt

PROCESS $i

# === THE SECOND INPUT FILE HAS THE SAME FORMAT AND CAN BE PROCESSED IMMEDIATELY ===
MARKER SNP
DEFAULTWEIGHT 155
ALLELE allele1 allele0
EFFECT Estimate
STDERR Std_Error
PVALUE P_Value

PROCESS 

# === CARRY OUT AN INTERIM ANALYSIS OF THE FIRST FOUR FILES ===
OUTFILE MetaAnalysis_MIS_GEMMA_covar2_aim1_aim2DeltaGEMMA_${pheno}_ .tbl

VERBOSE ON
ANALYZE
" > ../scripts/44_METALanalysis_GEMMA_aim1_aim2Delta_GEMMA_${pheno}.txt
done

# nano
ls ${PROJECT_DIR}/Imputation_aim2/coefficients_summary*GEMMA_SNP.txt

${PROJECT_DIR}/Imputation_aim2/coefficients_summary_dc2_avg_vm_6_0_GEMMA_SNP.txt
${PROJECT_DIR}/Imputation_aim2/coefficients_summary_log2_alpha_Carotene_6_0_GEMMA_SNP.txt
${PROJECT_DIR}/Imputation_aim2/coefficients_summary_log2_beta_Cryptoxanthin_6_0_GEMMA_SNP.txt
${PROJECT_DIR}/Imputation_aim2/coefficients_summary_log2_Serumlutein_zeaxanthin_6_0_GEMMA_SNP.txt
${PROJECT_DIR}/Imputation_aim2/coefficients_summary_log2_Total_beta_Carotene_6_0_GEMMA_SNP.txt
${PROJECT_DIR}/Imputation_aim2/coefficients_summary_log2_Total_Lycopene_6_0_GEMMA_SNP.txt
${PROJECT_DIR}/Imputation_aim2/coefficients_summary_log2_Total_serumCarotenoid_6_0_GEMMA_SNP.txt

# write the following into ../scripts/43_run_METAL_Delta.swarm
metal < ${PROJECT_DIR}/scripts/44_METALanalysis_GEMMA_aim1_aim2Delta_GEMMA_log2_SerumalphaCarotene.txt
metal < ${PROJECT_DIR}/scripts/44_METALanalysis_GEMMA_aim1_aim2Delta_GEMMA_log2_serumcarotenoid.txt
metal < ${PROJECT_DIR}/scripts/44_METALanalysis_GEMMA_aim1_aim2Delta_GEMMA_log2_Serumcryptoxanthin.txt
metal < ${PROJECT_DIR}/scripts/44_METALanalysis_GEMMA_aim1_aim2Delta_GEMMA_log2_Serumlutein_zeaxanthin.txt
metal < ${PROJECT_DIR}/scripts/44_METALanalysis_GEMMA_aim1_aim2Delta_GEMMA_log2_SerumTotal_beta_Carotene.txt
metal < ${PROJECT_DIR}/scripts/44_METALanalysis_GEMMA_aim1_aim2Delta_GEMMA_log2_SerumTotal_Lycopene.txt
metal < ${PROJECT_DIR}/scripts/44_METALanalysis_GEMMA_aim1_aim2Delta_GEMMA_skincarotenoid.txt

swarm --file ../../scripts/44_run_METAL_Delta_GEMMA.swarm --gb-per-process 32 -t 8 --verbose 1 --time 8:00:00 


# Merge the meta-analysis result with the two input files
# run the Merge_meta_association.R and get the *merge12.txt files for GEMMA results
