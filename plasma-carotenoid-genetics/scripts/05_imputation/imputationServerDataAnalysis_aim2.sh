#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---
# mode and modules
# NOTE: originally run in an interactive HPC session (sinteractive --mem=100g --cpus-per-task=8 --time=24:00:00); request equivalent resources on your system.

# 1. directories and paths
IMPDIR=${PROJECT_DIR}/Imputation_aim2
cd $IMPDIR

# input data were downloaded from MIS and TOPMed imputation server and saved at
$IMPDIR/output/MIS

# 2. Prepare PLINK files
# 2.1 Convert the imputed dose.vcf files to plink files and do the quality score filtration
# Reference: https://www.biostars.org/p/205856/
module load plink/1.9.0-beta4.4

SERVER=MIS

mkdir plinkout/$SERVER
cd plinkout/$SERVER

for chr in {1..22}; do
  gunzip $IMPDIR/output/$SERVER/chr$chr.info.gz
  plink --vcf $IMPDIR/output/$SERVER/chr$chr.dose.vcf.gz --make-bed --out s1
  plink --bfile s1 --bmerge s1 --merge-mode 6
  plink --bfile s1 --exclude $IMPDIR/output/$SERVER/snps-excluded.txt --make-bed --out s2
  plink --bfile s2 --list-duplicate-vars
  plink --bfile s2 --exclude plink.dupvar --make-bed --out s3
  plink --bfile s3 --qual-scores $IMPDIR/output/$SERVER/chr$chr.info 7 1 1 --qual-threshold 0.3 --make-bed --out chr$chr.$SERVER.Rsq03
done

#plink --bfile s1 --exclude plink.missnp --make-bed --out s2

# 2.2 Get a list of all PLINK files
find . -name "*.bim" | grep -e "chr" | sort -V > ForMerge_${SERVER}_Rsq03.list ;
sed -i 's/.bim//g' ForMerge_${SERVER}_Rsq03.list ;

# 2.3 Merge all projects into a single PLINK file
# the merging needs a very large RAM, so submit job with sbatch
#! /bin/bash
set -euo
module load plink/1.9.0-beta4.4
cd ${PROJECT_DIR}/Imputation_aim2/plinkout/$SERVER
plink --merge-list ForMerge_${SERVER}_Rsq03.list --make-bed --out Merged_A2_${SERVER}_Rsq03 ;

sbatch --cpus-per-task=8 --mem=500g --partition=largemem --time=4:00:00 ../scripts/11_imputation_plink_merge_MIS_aim2.sh

# 3. QC

cd ${PROJECT_DIR}/Imputation_aim2/plinkout/$SERVER

RAWDATA=${PROJECT_DIR}/Imputation_aim2/plinkout/$SERVER/Merged_A2_${SERVER}_Rsq03

PREFIX=Merged_A2_${SERVER}_Rsq03

# 3.1 check at the earlier stage to determin parameters for SNPs exclusion ###########################
# Genotyping efficiency/missing rate statistics
plink \
--bfile ${RAWDATA} \
--missing \
--out ${RAWDATA}_missstat

# Allele frequency statistics
plink --bfile ${RAWDATA} \
--freq \
--out ${RAWDATA}_mafstat

# Hardy-Weinberg Equilibrium (HWE) test statistics
plink --bfile ${RAWDATA} \
--hardy \
--out ${RAWDATA}_hwestat 

# 3.2 Exclude SNPs with missing rate per MAF > 0.05 and HWE <= 0.00001
plink \
--bfile $RAWDATA \
--chr 1-22 \
--mind 0.1 \
--geno 0.1 \
--maf 0.05 \
--hwe 0.001 \
--make-bed \
--out ${PREFIX}_SNPClean

# 3.3 SNP QC and cleanup
plink \
--bfile ${PREFIX}_SNPClean \
--indep-pairwise 50 5 0.05 \
--out ${PREFIX}_LD_50_5_005

plink \
--bfile ${PREFIX}_SNPClean \
--extract ${PREFIX}_LD_50_5_005.prune.in \
--make-bed \
--out ${PREFIX}_LD-Pruned

# Pairwise comparisions of samples, relatenes calculated / Pairwise IBD estimation
# my PI_HAT ranges from 0 to 1 
plink \
--bfile ${PREFIX}_LD-Pruned \
--genome \
--threads 10 \
--out ${PREFIX}

# Sample heterozygosity 
plink \
--bfile ${PREFIX}_SNPClean \
--het \
--out $PREFIX

# Genotyping efficiency
plink \
--bfile ${PREFIX}_SNPClean \
--missing \
--out ${PREFIX}_sampleMissing

# copy to local for plotting

# 3.4 sample cleanup, QC and PCA
EXCLUDE=${PROJECT_DIR}/supporting_files/samples2exclude_aim2_ID.txt

############################################### correct the FID with _R for the samples from $EXCLUDE
nano Merged_A2_MIS_Rsq03_SNPClean.fam
# correct the FID, IID manually, then re-do the sample clean, meanwhile update the $EXCLUDE file with the FID, IID similar to the .fam file
# sample clean
plink \
--bfile ${PREFIX}_SNPClean \
--remove $EXCLUDE \
--make-bed \
--out ${PREFIX}_SNPClean_SampleClean

# before updating
# -rw-r----- 1 user user  329673963 Jul  4 14:02 Merged_A2_MIS_Rsq03_SNPClean_SampleClean.bed
# -rw-r----- 1 user user  255045696 Jul  4 14:02 Merged_A2_MIS_Rsq03_SNPClean_SampleClean.bim
# -rw-r----- 1 user user       4104 Sep 14 14:45 Merged_A2_MIS_Rsq03_SNPClean.fam
# after updating 15 individuals were excluded, remaining 161 individuals
# -rw-r----- 1 user user  307196193 Sep 14 14:46 Merged_A2_MIS_Rsq03_SNPClean_SampleClean.bed
# -rw-r----- 1 user user  255045696 Sep 14 14:46 Merged_A2_MIS_Rsq03_SNPClean_SampleClean.bim
# -rw-r----- 1 user user       3703 Sep 14 14:46 Merged_A2_MIS_Rsq03_SNPClean_SampleClean.fam

# convert to vcf
plink \
--bfile ${PREFIX}_SNPClean_SampleClean \
--recode vcf-iid \
--out ${PREFIX}_SNPClean_SampleClean

# LD based SNP pruning
plink \
--bfile ${PREFIX}_SNPClean_SampleClean \
--indep-pairwise 50 10 0.1 \
--out ${PREFIX}_SNPClean_SampleClean_LD_50_10_01

plink \
--bfile ${PREFIX}_SNPClean_SampleClean \
--extract ${PREFIX}_SNPClean_SampleClean_LD_50_10_01.prune.in \
--make-bed \
--out ${PREFIX}_SNPClean_SampleClean_LD-Pruned

# Pairwise comparisions of samples, relatenes calculated / Pairwise IBD estimation
# my PI_HAT ranges from 0 to 1 
plink \
--bfile ${PREFIX}_SNPClean_SampleClean_LD-Pruned \
--genome \
--threads 10 \
--out ${PREFIX}_SNPClean_SampleClean_genome

# Multidimensional scaling plots
plink \
--bfile ${PREFIX}_SNPClean_SampleClean_LD-Pruned \
--read-genome ${PREFIX}_SNPClean_SampleClean_genome.genome \
--cluster \
--mds-plot 6 \
--out ${PREFIX}_SNPClean_SampleClean_MDS

# copy to local for plotting @ ${CAROT_WORKDIR}/PLINK_output_aim2
