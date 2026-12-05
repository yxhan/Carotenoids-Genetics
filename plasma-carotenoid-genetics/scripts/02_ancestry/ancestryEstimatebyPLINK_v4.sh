#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---

# In order to make the data overlapped better with the 1000Genomes data
# ancestryEstimationbyPLINK_v2.sh changes the order of pruning -- merge to merge -- pruning
# ancestryEstimationbyPLINK_v2.sh changes the parameters of cleaning the data, that performed by getQCbyPLINK_V4.sh
# which the main change is from --maf 0.01 \ --hwe 0.00001 \ TO # --maf 0.05 \ --hwe 0.001 \


# mode and modules
# NOTE: originally run in an interactive HPC session (sinteractive --mem=32g --cpus-per-task=8 --time=24:00:00); request equivalent resources on your system.
module load plink

# directories and paths
WORKDIR=${PROJECT_DIR}
cd $WORKDIR

qcdir=$WORKDIR/PLINK_output_v4


################# Ancestry estimation based on reference samples of known ethnicities #################
# Ref: https://meyer-lab-cshl.github.io/plinkQC/articles/AncestryCheck.html

# set up
qcdir=./PLINK_output_v4
refdir=${REF_DIR}/1000Genomes
name=CarotenoidsGWAS_SNPClean_SampleClean
refname=all_phase3

cd $qcdir

## Match study genotypes and reference data
# Filter reference and study data for non A-T or G-C SNPs
awk 'BEGIN {OFS="\t"} ($5$6 == "GC" || $5$6 == "CG" || $5$6 == "AT" || $5$6 == "TA") {print $2}' \
$name.bim  > $name.ac_gt_snps

awk 'BEGIN {OFS="\t"} ($5$6 == "GC" || $5$6 == "CG" || $5$6 == "AT" || $5$6 == "TA") {print $2}' \
$refdir/$refname.bim  > $refname.ac_gt_snps

# could not process by plink1.9, so processed by plink2
module load plink/2.3-alpha

plink2 \
--bfile  $refdir/$refname \
--exclude $refname.ac_gt_snps \
--allow-extra-chr 0 \
--make-bed \
--threads 8 \
--out $refname.no_ac_gt_snps

# this step can do by plink1.9
module load plink/1.9.0-beta4.4

plink \
--bfile $name \
--exclude $name.ac_gt_snps \
--make-bed \
--out $name.no_ac_gt_snps

################################ this line above is similar with the earlier version: ancestryEstimationbyPLINK.sh ####
# Prune study data
# plink \
# --bfile $name.no_ac_gt_snps \
# --indep-pairwise 50 10 0.1 \
# --out $name.no_ac_gt_snps.LD

# plink \
# --bfile $name.no_ac_gt_snps \
# --extract $name.no_ac_gt_snps.LD.prune.in \
# --make-bed \
# --out $name.pruned

# Filter reference data for the same SNP set as in study
plink \
--bfile  $refdir/$refname \
--extract $name.no_ac_gt_snps.bim \
--allow-extra-chr 0 \
--make-bed \
--out $refname.matched

# Check and correct chromosome mismatch
awk 'BEGIN {OFS="\t"} FNR==NR {a[$2]=$1; next} ($2 in a && a[$2] != $1) {print a[$2],$2}' \
$refname.matched.bim $name.no_ac_gt_snps.bim | \
sed -n '/^[XY]/!p' > $refname.matched.toUpdateChr
# $name.pruned.bim $refname.pruned.bim | \

plink \
--bfile $refname.matched \
--update-chr $refname.matched.toUpdateChr 1 2 \
--make-bed \
--out $refname.matched.updateChr

# Position mismatch
awk 'BEGIN {OFS="\t"} FNR==NR {a[$2]=$4; next} ($2 in a && a[$2] != $4) {print a[$2],$2}' \
$refname.matched.bim $name.no_ac_gt_snps.bim > $refname.matched.toUpdatePos 

# Possible allele flips
awk 'BEGIN {OFS="\t"} FNR==NR {a[$1$2$4]=$5$6; next} ($1$2$4 in a && a[$1$2$4] != $5$6 && a[$1$2$4] != $6$5) {print $2}' \
$refname.matched.bim $name.no_ac_gt_snps.bim > $refname.matched.toFlip 

# Upate positions and flip alleles
plink \
--bfile $refname.matched.updateChr \
--update-map $refname.matched.toUpdatePos  1 2 \
--flip $refname.matched.toFlip  \
--make-bed \
--out $refname.matched.flipped

# Remove mismatches
awk 'BEGIN {OFS="\t"} FNR==NR {a[$1$2$4]=$5$6; next} ($1$2$4 in a && a[$1$2$4] != $5$6 && a[$1$2$4] != $6$5) {print $2}' \
$refname.matched.bim $name.no_ac_gt_snps.bim > $refname.matched.mismatch

plink \
--bfile $refname.matched.flipped \
--exclude $refname.matched.mismatch \
--make-bed \
--out $refname.matched.clean

## Merge study genotypes and reference data
plink \
--bfile $name.no_ac_gt_snps \
--bmerge $refname.matched.clean.bed $refname.matched.clean.bim $refname.matched.clean.fam \
--make-bed \
--out $name.$refname.matched.merge

# Flip strand for selected SNPs in FILE1 genotype files
plink \
--bfile $name.no_ac_gt_snps \
--flip $name.$refname.matched.merge-merge.missnp \
--make-bed \
--out $name.flipped

# second round of Merge study genotypes and reference data
plink \
--bfile $name.flipped \
--bmerge $refname.matched.clean.bed $refname.matched.clean.bim $refname.matched.clean.fam \
--make-bed \
--out $name.$refname.matched.merge2

# third round of merge, exclude the 21 mis-matched variants from the second round of merge

plink \
--bfile $name.flipped \
--exclude $name.$refname.matched.merge2-merge.missnp \
--make-bed \
--out $name.flipped.clean

plink \
--bfile $name.flipped.clean \
--bmerge $refname.matched.clean.bed $refname.matched.clean.bim $refname.matched.clean.fam \
--make-bed \
--out $name.$refname.matched.merge3


############################### try without pruning to improve the plotting ##################################
# Pairwise comparisions of samples, relatenes calculated / Pairwise IBD estimation
# my PI_HAT ranges from 0 to 1 
plink \
--bfile $name.$refname.matched.merge3  \
--genome \
--threads 10 \
--out $name.$refname.matched.merge3

# Multidimensional scaling plots ###
plink \
--bfile $name.$refname.matched.merge3 \
--read-genome $name.$refname.matched.merge3.genome \
--cluster \
--mds-plot 6 \
--out $name.$refname.matched.merge3

# copy to local for plotting

## analysis stop here without pruning and the PCA (ancestry_pca_merge3.png) looks good











#######################################################################################
## Prune merged data
plink \
--bfile $name.$refname.matched.merge3 \
--indep-pairwise 50 10 0.1 \
--out $name.$refname.matched.merge3.LD

# 100 20 0.3

plink \
--bfile $name.$refname.matched.merge3 \
--extract $name.$refname.matched.merge3.LD.prune.in \
--make-bed \
--out $name.$refname.matched.merge3.pruned

# Pairwise comparisions of samples, relatenes calculated / Pairwise IBD estimation
# my PI_HAT ranges from 0 to 1 
plink \
--bfile $name.$refname.matched.merge3.pruned \
--genome \
--threads 10 \
--out $name.$refname.matched.merge3.pruned

# Multidimensional scaling plots ###
plink \
--bfile $name.$refname.matched.merge3.pruned \
--read-genome $name.$refname.matched.merge3.pruned.genome \
--cluster \
--mds-plot 6 \
--out $name.$refname.matched.merge3.pruned

# copy to local for plotting

############################### update pruning parameters to improve the plotting ##################################
# rare variants removal
# pruning parameters
# markers independent/informative to each group

## Prune merged data
plink \
--bfile $name.$refname.matched.merge3 \
--indep-pairwise 100 20 0.3 \
--out $name.$refname.matched.merge3.LD_100_20_03

plink \
--bfile $name.$refname.matched.merge3 \
--extract $name.$refname.matched.merge3.LD_100_20_03.prune.in \
--make-bed \
--out $name.$refname.matched.merge3.LD_100_20_03.pruned 

# Pairwise comparisions of samples, relatenes calculated / Pairwise IBD estimation
# my PI_HAT ranges from 0 to 1 
plink \
--bfile $name.$refname.matched.merge3.LD_100_20_03.pruned  \
--genome \
--threads 10 \
--out $name.$refname.matched.merge3.LD_100_20_03.pruned 

# Multidimensional scaling plots ###
plink \
--bfile $name.$refname.matched.merge3.LD_100_20_03.pruned \
--read-genome $name.$refname.matched.merge3.LD_100_20_03.pruned.genome \
--cluster \
--mds-plot 6 \
--out $name.$refname.matched.merge3.LD_100_20_03.pruned

# copy to local for plotting


############################### update pruning parameters to improve the plotting (Round 3) ##################################
## Prune merged data
plink \
--bfile $name.$refname.matched.merge3 \
--indep-pairwise 200 50 0.5 \
--out $name.$refname.matched.merge3.LD_200_50_05

plink \
--bfile $name.$refname.matched.merge3 \
--extract $name.$refname.matched.merge3.LD_200_50_05.prune.in \
--make-bed \
--out $name.$refname.matched.merge3.LD_200_50_05.pruned 

# Pairwise comparisions of samples, relatenes calculated / Pairwise IBD estimation
# my PI_HAT ranges from 0 to 1 
plink \
--bfile $name.$refname.matched.merge3.LD_200_50_05.pruned  \
--genome \
--threads 10 \
--out $name.$refname.matched.merge3.LD_200_50_05.pruned 

# Multidimensional scaling plots ###
plink \
--bfile $name.$refname.matched.merge3.LD_200_50_05.pruned \
--read-genome $name.$refname.matched.merge3.LD_200_50_05.pruned.genome \
--cluster \
--mds-plot 6 \
--out $name.$refname.matched.merge3.LD_200_50_05.pruned

# copy to local for plotting


############################### update pruning parameters to improve the plotting (Round 4) ##################################
## Prune merged data
plink \
--bfile $name.$refname.matched.merge3 \
--indep-pairwise 500 100 0.5 \
--out $name.$refname.matched.merge3.LD_500_100_05

plink \
--bfile $name.$refname.matched.merge3 \
--extract $name.$refname.matched.merge3.LD_500_100_05.prune.in \
--make-bed \
--out $name.$refname.matched.merge3.LD_500_100_05.pruned 

# Pairwise comparisions of samples, relatenes calculated / Pairwise IBD estimation
# my PI_HAT ranges from 0 to 1 
plink \
--bfile $name.$refname.matched.merge3.LD_500_100_05.pruned  \
--genome \
--threads 10 \
--out $name.$refname.matched.merge3.LD_500_100_05.pruned 

# Multidimensional scaling plots ###
plink \
--bfile $name.$refname.matched.merge3.LD_500_100_05.pruned \
--read-genome $name.$refname.matched.merge3.LD_500_100_05.pruned.genome \
--cluster \
--mds-plot 6 \
--out $name.$refname.matched.merge3.LD_500_100_05.pruned

# copy to local for plotting


############################### update pruning parameters to improve the plotting (Round 5) ##################################
## Prune merged data
plink \
--bfile $name.$refname.matched.merge3 \
--indep-pairwise 250 100 0.6 \
--out $name.$refname.matched.merge3.LD_250_100_06

plink \
--bfile $name.$refname.matched.merge3 \
--extract $name.$refname.matched.merge3.LD_250_100_06.prune.in \
--make-bed \
--out $name.$refname.matched.merge3.LD_250_100_06.pruned 

# Pairwise comparisions of samples, relatenes calculated / Pairwise IBD estimation
# my PI_HAT ranges from 0 to 1 
plink \
--bfile $name.$refname.matched.merge3.LD_250_100_06.pruned  \
--genome \
--threads 10 \
--out $name.$refname.matched.merge3.LD_250_100_06.pruned 

# Multidimensional scaling plots ###
plink \
--bfile $name.$refname.matched.merge3.LD_250_100_06.pruned \
--read-genome $name.$refname.matched.merge3.LD_250_100_06.pruned.genome \
--cluster \
--mds-plot 6 \
--out $name.$refname.matched.merge3.LD_250_100_06.pruned

# copy to local for plotting


############################### update pruning parameters to improve the plotting (Round 6) ##################################
## Prune merged data
plink \
--bfile $name.$refname.matched.merge3 \
--indep-pairwise 250 100 0.75 \
--out $name.$refname.matched.merge3.LD_250_100_075

plink \
--bfile $name.$refname.matched.merge3 \
--extract $name.$refname.matched.merge3.LD_250_100_075.prune.in \
--make-bed \
--out $name.$refname.matched.merge3.LD_250_100_075.pruned 

# Pairwise comparisions of samples, relatenes calculated / Pairwise IBD estimation
# my PI_HAT ranges from 0 to 1 
plink \
--bfile $name.$refname.matched.merge3.LD_250_100_075.pruned  \
--genome \
--threads 10 \
--out $name.$refname.matched.merge3.LD_250_100_075.pruned 

# Multidimensional scaling plots ###
plink \
--bfile $name.$refname.matched.merge3.LD_250_100_075.pruned \
--read-genome $name.$refname.matched.merge3.LD_250_100_075.pruned.genome \
--cluster \
--mds-plot 6 \
--out $name.$refname.matched.merge3.LD_250_100_075.pruned

# copy to local for plotting


############################### update pruning parameters to improve the plotting (Round 7) ##################################
## Prune merged data
plink \
--bfile $name.$refname.matched.merge3 \
--indep-pairwise 300 150 0.9 \
--out $name.$refname.matched.merge3.LD_300_150_09

plink \
--bfile $name.$refname.matched.merge3 \
--extract $name.$refname.matched.merge3.LD_300_150_09.prune.in \
--make-bed \
--out $name.$refname.matched.merge3.LD_300_150_09.pruned 

# Pairwise comparisions of samples, relatenes calculated / Pairwise IBD estimation
# my PI_HAT ranges from 0 to 1 
plink \
--bfile $name.$refname.matched.merge3.LD_300_150_09.pruned  \
--genome \
--threads 10 \
--out $name.$refname.matched.merge3.LD_300_150_09.pruned 

# Multidimensional scaling plots ###
plink \
--bfile $name.$refname.matched.merge3.LD_300_150_09.pruned \
--read-genome $name.$refname.matched.merge3.LD_300_150_09.pruned.genome \
--cluster \
--mds-plot 6 \
--out $name.$refname.matched.merge3.LD_300_150_09.pruned

# copy to local for plotting

