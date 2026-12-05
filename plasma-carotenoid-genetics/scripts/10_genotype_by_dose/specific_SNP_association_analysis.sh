#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---

# this script help to perform the specific SNP association test
# NOTE: originally run in an interactive HPC session (sinteractive --mem=60g --cpus-per-task=8 --time=8:00:00); request equivalent resources on your system.
WORKDIR=${PROJECT_DIR}/Imputation_aim2
cd $WORKDIR
# find the genotype for the specific SNPs from VCF file:
AIM2VCF=${PROJECT_DIR}/Imputation_aim2/plinkout/MIS/Merged_A2_MIS_Rsq03_SNPClean_SampleClean.vcf

# the specific/significant SNPs for association testing are from Aim1 analysis:
AIM1PLINK=${PROJECT_DIR}/Imputation/plinkout/MIS/*sig5x10e-4*
${PROJECT_DIR}/Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumalphaCarotene.covar_mds_c2.sig5x10e-4.PLINK.txt
${PROJECT_DIR}/Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_serumcarotenoid.covar_mds_c2.sig5x10e-4.PLINK.txt
${PROJECT_DIR}/Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumcryptoxanthin.covar_mds_c2.sig5x10e-4.PLINK.txt
${PROJECT_DIR}/Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumlutein_zeaxanthin.covar_mds_c2.sig5x10e-4.PLINK.txt
${PROJECT_DIR}/Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_beta_Carotene.covar_mds_c2.sig5x10e-4.PLINK.txt
${PROJECT_DIR}/Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_Lycopene.covar_mds_c2.sig5x10e-4.PLINK.txt
${PROJECT_DIR}/Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar_mds_c2.sig5x10e-4.PLINK.txt

AIM1GEMMA=${PROJECT_DIR}/Imputation/output/*sig5x10e-4.GEMMA*
${PROJECT_DIR}/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumalphaCarotene.covar2.sig5x10e-4.GEMMA.txt
${PROJECT_DIR}/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_serumcarotenoid.covar2.sig5x10e-4.GEMMA.txt
${PROJECT_DIR}/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumcryptoxanthin.covar2.sig5x10e-4.GEMMA.txt
${PROJECT_DIR}/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumlutein_zeaxanthin.covar2.sig5x10e-4.GEMMA.txt
${PROJECT_DIR}/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_beta_Carotene.covar2.sig5x10e-4.GEMMA.txt
${PROJECT_DIR}/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_Lycopene.covar2.sig5x10e-4.GEMMA.txt
${PROJECT_DIR}/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar2.sig5x10e-4.GEMMA.txt

# testing data
AIM1serum=${PROJECT_DIR}/Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.covar_mds_c2.sig5x10e-6.PLINK.txt
AIM1skin=${PROJECT_DIR}/Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar_mds_c2.sig5x10e-6.PLINK.txt

# To select SNPs from aim2 VCF that match the SNP IDs in aim1 txt
module load bcftools
grep -v '^#' $AIM1skin | awk '{print $2}' > Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar_mds_c2.sig5x10e-6.PLINK.snpID.txt
bcftools view -i 'ID=@Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar_mds_c2.sig5x10e-6.PLINK.snpID.txt' \
-Ov -o Merged_A2_MIS_skincarotenoid.covar_mds_c2.sig5x10e-6.PLINK_filtered_snps.vcf $AIM2VCF

# process multiple files together - PLINK files
printf '#!/bin/bash\n' > ../scripts/201_select_snp_from_vcf.sh
echo "module load bcftools" >> ../scripts/201_select_snp_from_vcf.sh
for f in $AIM1PLINK; do
      fName=$(basename $f | cut -d . -f 1-5)
      echo "grep -v '^#' $f | awk '{print \$2}' > $WORKDIR/$fName.snpID.txt"
      echo "bcftools view -i 'ID=@$fName.snpID.txt' -Ov -o $WORKDIR/$fName.vcf $AIM2VCF"
      echo "grep -v '^##' $WORKDIR/$fName.vcf > $WORKDIR/$fName.vcf.txt"
done >> ../scripts/201_select_snp_from_vcf.sh

sbatch --cpus-per-task=8 --mem=80g --time=8:00:00 ../scripts/201_select_snp_from_vcf.sh

# copy to local for plotting

# process multiple files together - GEMMA files
printf '#!/bin/bash\n' > ../scripts/201_select_snp_from_vcf_gemma.sh
echo "module load bcftools" >> ../scripts/201_select_snp_from_vcf_gemma.sh
for f in $AIM1GEMMA; do
      fName=$(basename $f | cut -d . -f 1-5)    
      echo "grep -v '^#' $f | awk '{print \$2}' > $WORKDIR/$fName.snpID.txt"
      echo "bcftools view -i 'ID=@$fName.snpID.txt' -Ov -o $WORKDIR/$fName.vcf $AIM2VCF"
      echo "grep -v '^##' $WORKDIR/$fName.vcf > $WORKDIR/$fName.vcf.txt"
done >> ../scripts/201_select_snp_from_vcf_gemma.sh

sbatch --cpus-per-task=8 --mem=80g --time=8:00:00 ../scripts/201_select_snp_from_vcf_gemma.sh
