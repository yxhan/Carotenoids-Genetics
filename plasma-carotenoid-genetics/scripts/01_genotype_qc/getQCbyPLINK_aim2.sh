#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---

# this version is adapted form getQCbyPLINK_v4.sh to process the aim2 data
# use similar parameters with aim1 data on within  getQCbyPLINK_v4.sh 
# --maf 0.01 \ --hwe 0.00001 \ TO # --maf 0.05 \ --hwe 0.001 \

# mode and modules
# NOTE: originally run in an interactive HPC session (sinteractive --mem=100g --cpus-per-task=8 --time=4:00:00); request equivalent resources on your system.
module load plink/1.9.0-beta4.4

# directories and paths
WORKDIR=${PROJECT_DIR}
cd $WORKDIR

mkdir PLINK_output_aim2
qcdir=$WORKDIR/PLINK_output_aim2

# combined data from plate 1, 2 and 3
RAWFILE=${PROJECT_DIR}/GenomeStudio_output/PLINK_280423_0413/NMGTH3A2

cd $qcdir

# convert Genome Studio output format into .bed file
plink \
--file $RAWFILE \
--make-bed \
--out RAW_DATA_A2

RAWDATA=RAW_DATA_A2

###################### check at the earlier stage to determine parameters for SNPs exclusion ###########################
### Apply QC filters ###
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

### check the range by Rscript ###
#  cd ${CAROT_WORKDIR}/PLINK_output_aim2 on MacBook
###################### check at the earlier stage to determin parameters for SNPs exclusion ###########################

# Basic Stats
PREFIX=CarotenoidsGWAS_A2

# # Exclude SNPs with missing rate per SNP > 0.05 and HWE <= 0.00001
# change from --maf 0.01 \ --hwe 0.00001 \ TO # --maf 0.05 \ --hwe 0.001 \
plink \
--bfile $RAWDATA \
--chr 1-23 \
--mind 0.1 \
--geno 0.1 \
--maf 0.05 \
--hwe 0.001 \
--make-bed \
--out ${PREFIX}_SNPClean

## Sample QC
# Sample heterozygosity / Inbreeding coefficients
# this automatically skips male X and Y thank goodness 
# so the F values range from -0.1 to 0.1. From reading the PLINK website, it seems like the farther away from 0 F is, 
# the more it suggests inbreeding, and it may need to be filtered out. negative values are “more random than random” 
# which is usually fine, but if it’s too negative then it may suggest contamination 

plink \
--bfile ${PREFIX}_SNPClean \
--split-x hg19 no-fail \
--make-bed \
--out ${PREFIX}_splitX

plink \
--bfile ${PREFIX}_splitX \
--het \
--out $PREFIX

## stop here for now to focus on the imputation

# LD based SNP pruning
# 50 5 0.05 - first value is window size (50 SNPs), second value is how many SNPs/”steps” you move when you move the window (10 SNPs), 
# third value is the r^2. The larger the threshold, the less stringent, and the larger the window, the less stringent. 

plink \
--bfile ${PREFIX}_splitX  \
--indep-pairwise 50 5 0.05 \
--out ${PREFIX}_LD_50_5_005

plink \
--bfile ${PREFIX}_splitX  \
--extract ${PREFIX}_LD_50_5_005.prune.in \
--make-bed \
--out ${PREFIX}_LD-Pruned

# Pairwise comparisions of samples, relatenes calculated / Pairwise IBD estimation
# my PI_HAT ranges from 0 to 1 
plink \
--bfile ${PREFIX}_LD-Pruned \
--genome \
--threads 10 \
--out ${PREFIX}_genome

# Sex check
plink \
--bfile ${PREFIX}_LD-Pruned \
--check-sex \
--out ${PREFIX}_SexCheck

# Genotyping efficiency
plink \
--bfile ${PREFIX}_splitX  \
--missing \
--out ${PREFIX}_sampleMissing

### Multidimensional scaling plots ###
#plink \
#--bfile ${PREFIX}_LD-Pruned \
#--read-genome ${PREFIX}_genome.genome \
#--cluster \
#--mds-plot 6 \
#--out ${PREFIX}_MDS

# copy to local for plotting

#### Remove samples that are related
EXCLUDE=${PROJECT_DIR}/supporting_files/samples2exclude_aim2.txt

# sample Clean
plink \
--bfile ${PREFIX}_SNPClean \
--remove $EXCLUDE \
--make-bed \
--out ${PREFIX}_SNPClean_SampleClean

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

# copy to local for plotting

# calculate PCA for scree plotting
plink \
--bfile ${PREFIX}_SNPClean_SampleClean_LD-Pruned \
--pca 6 \
--out ${PREFIX}_SNPClean_SampleClean_PCA

# copy to local for plotting
