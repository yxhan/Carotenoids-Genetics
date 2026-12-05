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
module load GCTA # GCTA  1.94.3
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
HERITA=${PROJECT_DIR}/skin_plasma_discordance/CarotenoidsGWAS_SNPClean_SampleClean_heritability_skin_plasma_discordance_mds.txt
for i in ${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_discordance_resid*.txt; do
fname=$(basename $i)
rname=heritability_${fname}
echo "gcta --grm $name --pheno $i --reml --out $name --thread-num 10 >> $HERITA"
done > ../scripts/31_heritability_analysis_mds_discordance.sh

sbatch --cpus-per-task=4 --mem=20g --gres=lscratch:100 --time=2:00:00 ../scripts/31_heritability_analysis_mds_discordance.sh

grep -e "pheno" -e "V(G)/Vp" ${PROJECT_DIR}/skin_plasma_discordance/CarotenoidsGWAS_SNPClean_SampleClean_heritability_skin_plasma_discordance_mds.txt \
> ${PROJECT_DIR}/skin_plasma_discordance/CarotenoidsGWAS_SNPClean_SampleClean_heritability_skin_plasma_discordance_mds_ratio.txt 


#### the heritability value are very low -  sample size is too small or heritability is low, so only compute by the whole cohort, with MDS and covar
awk 'BEGIN{OFS="\t"} NR==1{print $1,$2,$4,$5,$6,$7,$8,$9; next} {print $1,$2,$4,$5,$6,$7,$8,$9}' \
${PROJECT_DIR}/PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_MDS.mds \
> ${PROJECT_DIR}/PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_MDS_qcovar.txt

gcta \
  --grm CarotenoidsGWAS_SNPClean_SampleClean \
  --pheno ${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_discordance_resid.txt \
  --reml \
  --qcovar ${PROJECT_DIR}/PLINK_output_v4/CarotenoidsGWAS_SNPClean_SampleClean_MDS_qcovar.txt \
  --out ${PROJECT_DIR}/skin_plasma_discordance/Heritability_skin_plasma_discordance_resid_mds_c1-6 \
  --thread-num 10

gcta \
  --grm CarotenoidsGWAS_SNPClean_SampleClean \
  --pheno ${PROJECT_DIR}/supporting_files/phenotype_from_Aim1datafile_skincarotenoid_discordance.txt \
  --reml \
  --out ${PROJECT_DIR}/skin_plasma_discordance/Heritability_skin_plasma_discordance_qcovar_mds_c1-6 \
  --thread-num 10

    
