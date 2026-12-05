#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---

# ref: https://yanglab.westlake.edu.cn/software/gcta/index.html#Overview
# GCTA - a tool for Genome-wide Complex Trait Analysis
# GREML: estimating the proportion of variance in a phenotype explained by all SNPs (i.e., the SNP-based heritability);
# Haseman-Elston regression to estimate SNP-based heritability for a trait and genetic correlation between two traits;

# NOTE: originally run in an interactive HPC session (sinteractive --mem=200g --cpus-per-task=8 --time=8:00:00); request equivalent resources on your system.
module load GCTA # GCTA  1.94.1

################################### Heritability Estimation in the original datasets ################################### 
WORKDIR=${PROJECT_DIR}
cd $WORKDIR
qcdir=$WORKDIR/PLINK_output_v4
cd $qcdir

name=CarotenoidsGWAS_SNPClean_SampleClean

# GCTA-GRM: calculating the genetic relationship matrix (GRM) from all the autosomal SNPs
gcta --bfile $name --autosome --maf 0.01 --make-grm --out $name --thread-num 10

# GCTA-GREML analysis: estimating the variance explained by the SNPs
gcta --grm $name --pheno $PHENO --reml --out $name --thread-num 10

################################### Heritability Estimation in the mds adjusted ancestral groups ################################### 
HERITA=$qcdir/CarotenoidsGWAS_SNPClean_SampleClean_heritability_mds.txt
for i in ${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_*_race_ethn_mds*.txt; do
fname=$(basename $i)
rname=heritability_${fname}
echo "gcta --grm $name --pheno $i --reml --out $name --thread-num 10 >> $HERITA"
done > ../scripts/30_heritability_analysis_mds.sh

sbatch --cpus-per-task=4 --mem=20g --gres=lscratch:100 --time=2:00:00 ../scripts/30_heritability_analysis_mds.sh

grep -e "pheno" -e "V(G)/Vp" ${PROJECT_DIR}/PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_heritability_mds.txt > CarotenoidsGWAS_SNPClean_SampleClean_heritability_mds_ratio.txt


# self-report ancestry
HERITA1=$qcdir/CarotenoidsGWAS_SNPClean_SampleClean_heritability.txt

for i in $(ls ${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_*_race_ethn*.txt | grep -v -e '_gemma\.txt' -e '_mds[1-4]\.txt'); do
echo "gcta --grm $name --pheno $i --reml --out $name --thread-num 10 >> $HERITA1"
done > ../scripts/30_heritability_analysis.sh

sbatch --cpus-per-task=4 --mem=20g --gres=lscratch:100 --time=2:00:00 ../scripts/30_heritability_analysis.sh


grep -e "pheno" -e "V(G)/Vp" ${PROJECT_DIR}/PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_heritability.txt > CarotenoidsGWAS_SNPClean_SampleClean_heritability_ratio.txt

################################################################################################################
PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_serumcarotenoid_race_ethn_mds1.txt
phenotype=log2_serumcarotenoid

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_serumcarotenoid_race_ethn_mds2.txt
phenotype=log2_serumcarotenoid

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_serumcarotenoid_race_ethn_mds3.txt
phenotype=log2_serumcarotenoid

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_serumcarotenoid_race_ethn_mds4.txt
phenotype=log2_serumcarotenoid

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_SerumalphaCarotene_race_ethn_mds1.txt
phenotype=log2_SerumalphaCarotene

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_SerumalphaCarotene_race_ethn_mds2.txt
phenotype=log2_SerumalphaCarotene

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_SerumalphaCarotene_race_ethn_mds3.txt
phenotype=log2_SerumalphaCarotene

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_SerumalphaCarotene_race_ethn_mds4.txt
phenotype=log2_SerumalphaCarotene

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_Serumcryptoxanthin_race_ethn_mds1.txt
phenotype=log2_Serumcryptoxanthin

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_Serumcryptoxanthin_race_ethn_mds2.txt
phenotype=log2_Serumcryptoxanthin

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_Serumcryptoxanthin_race_ethn_mds3.txt
phenotype=log2_Serumcryptoxanthin

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_Serumcryptoxanthin_race_ethn_mds4.txt
phenotype=log2_Serumcryptoxanthin

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_Serumlutein_zeaxanthin_race_ethn_mds1.txt
phenotype=log2_Serumlutein_zeaxanthin

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_Serumlutein_zeaxanthin_race_ethn_mds2.txt
phenotype=log2_Serumlutein_zeaxanthin

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_Serumlutein_zeaxanthin_race_ethn_mds3.txt
phenotype=log2_Serumlutein_zeaxanthin

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_Serumlutein_zeaxanthin_race_ethn_mds4.txt
phenotype=log2_Serumlutein_zeaxanthin

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_beta_Carotene_race_ethn_mds1.txt
phenotype=log2_SerumTotal_beta_Carotene

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_beta_Carotene_race_ethn_mds2.txt
phenotype=log2_SerumTotal_beta_Carotene

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_beta_Carotene_race_ethn_mds3.txt
phenotype=log2_SerumTotal_beta_Carotene

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_beta_Carotene_race_ethn_mds4.txt
phenotype=log2_SerumTotal_beta_Carotene

PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_Lycopene_race_ethn_mds1.txt
phenotype=log2_SerumTotal_Lycopene


PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_Lycopene_race_ethn_mds2.txt
phenotype=log2_SerumTotal_Lycopene


PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_Lycopene_race_ethn_mds3.txt
phenotype=log2_SerumTotal_Lycopene


PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_log2_SerumTotal_Lycopene_race_ethn_mds4.txt
phenotype=log2_SerumTotal_Lycopene


PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn_mds1.txt
phenotype=skincarotenoid


PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn_mds2.txt
phenotype=skincarotenoid



PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn_mds3.txt
phenotype=skincarotenoid


PHENO=${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_race_ethn_mds4.txt
phenotype=skincarotenoid


# GCTA-GREML analysis: estimating the variance explained by the SNPs
gcta --grm $name --pheno $PHENO --reml --out $name --thread-num 10
wc -l ${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_*_race_ethn4.txt

################################### Heritability Estimation in the mds adjusted ancestral groups specifically EAS and SAS ################################### 
HERITA_AS=$qcdir/CarotenoidsGWAS_SNPClean_SampleClean_heritability_mds_Asian.txt
for i in ${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_*_*AS.txt; do
fname=$(basename $i)
rname=heritability_${fname}
echo "gcta --grm $name --pheno $i --reml --out $name --thread-num 10 >> $HERITA_AS"
done > ../scripts/30_heritability_analysis_mds_Asian.sh

sbatch --cpus-per-task=4 --mem=80g --gres=lscratch:100 --time=2:00:00 ../scripts/30_heritability_analysis_mds_Asian.sh

grep -e "pheno" -e "V(G)/Vp" ${PROJECT_DIR}/PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_heritability_mds_Asian.txt > CarotenoidsGWAS_SNPClean_SampleClean_heritability_mds_Asian_ratio.txt

