#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---
# locuszoom 

# mode and modules
# NOTE: originally run in an interactive HPC session (sinteractive --mem=100g --cpus-per-task=24 --time=12:00:00); request equivalent resources on your system.
module load locuszoom 

# which locuszoom
#/usr/local/apps/locuszoom/1.3/bin/locuszoom

# directories
WORKDIR=${PROJECT_DIR}
cd $WORKDIR

mkdir locuszoom_dir

# input file
# filter SNPs from ./CarotenoidsGenetics/results/Merged_MIS_TOPMed_Rsq03_SNPClean_SampleClean.sig.gif.xlsx
# algorithm: PLINK | GEMMA
# p-value < 5E-8
# gif < 1.02

INFILE_MP=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_5e-8_gif1.02_PLINK.txt
INFILE_MG=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_5e-8_gif1.02_GEMMA.txt

locuszoom \
--metal $INFILE_MP \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 3 \
--start 116446886 \
--end 120446886

locuszoom \
--metal $INFILE_MP \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 9 \
--start 134358148 \
--end 134558148

locuszoom \
--metal $INFILE_MP \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 3 \
--start 190780892 \
--end 192780892

locuszoom \
--metal $INFILE_MP \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 5 \
--start 82673997 \
--end 84673997

##
locuszoom \
--metal $INFILE_MG \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 4 \
--start 55409515 \
--end 59424736

locuszoom \
--metal $INFILE_MG \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 1 \
--start 3390002 \
--end 5390002

locuszoom \
--metal $INFILE_MG \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 1 \
--start 218938135 \
--end 222938135


###################################################### redo plotting 2024-04##################################################
# need python 2.7 or 2to3 tool in order to run LocusZoom

which python2
/usr/bin/python2

python2 --version
Python 2.7.18

WORKDIR=${PROJECT_DIR}
INFILE_V=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean_sig5x10e-8_lambda1.02_gemma.txt

locuszoom \
--metal $INFILE_V \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 4 \
--start 186493166 \
--end   186972368

locuszoom \
--metal $INFILE \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 11 \
--start 35617039 \
--end   35875813

locuszoom \
--metal $INFILE_V \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 19 \
--start 883080 \
--end   904790

locuszoom \
--metal $INFILE_V \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 3 \
--start 118326398 \
--end   118926461

locuszoom \
--metal $INFILE_V \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 7 \
--start 25159875 \
--end   25183660

locuszoom \
--metal $INFILE_V \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--chr 9 \
--start 134358148 \
--end   134634983

# use the full statistic summary dataset, maybe too much noise? can't find correct signal

INFILE=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.txt

cat $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumalphaCarotene.covar2.lmm.assoc.txt > $INFILE
tail -n +2 $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_serumcarotenoid.covar2.lmm.assoc.txt >> $INFILE
tail -n +2 $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumcryptoxanthin.covar2.lmm.assoc.txt >> $INFILE
tail -n +2 $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumlutein_zeaxanthin.covar2.lmm.assoc.txt >> $INFILE
tail -n +2 $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_beta_Carotene.covar2.lmm.assoc.txt >> $INFILE
tail -n +2 $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_Lycopene.covar2.lmm.assoc.txt >> $INFILE
tail -n +2 $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar2.lmm.assoc.txt >> $INFILE

# sort by 1st and 3rd column
(head -n 1 $INFILE && tail -n +2 $INFILE | sort -k1,1 -k3,3n) > $WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.sorted.txt

# make MarkerNames as the first column in the format of chr1:ps
awk 'BEGIN {FS=OFS="\t"} {if(NR==1) {print "MarkerName", $0} else {print "chr"$1":"$3, $0}}' $WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.sorted.txt \
> $WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.chr.txt



# awk 'BEGIN{FS=OFS="\t"} {temp = $1; $1 = $2; $2 = temp; print}' Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.txt > Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.swapped.txt
INFILE=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.chr.txt

locuszoom \
--metal $INFILE \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--markercol MarkerName \
--pvalcol p_lrt \
--chr 4 \
--start 186493166 \
--end   186972368

# try the selected one
cp $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.sig5x10e-6.GEMMA.txt . 
INFILE_sig6=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.sig5x10e-6.GEMMA.txt

# sort by 1st and 3rd column and remove duplicate column names
(head -n 1 $INFILE_sig6 && tail -n +2 $INFILE_sig6 | sort -k1,1 -k3,3n | awk '!seen[$0]++' | sed '$d') \
> $WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.sig5x10e-6.GEMMA.sorted.txt

# make MarkerNames as the first column in the format of chr1:ps
awk 'BEGIN {FS=OFS="\t"} {if(NR==1) {print "MarkerName", $0} else {print "chr"$1":"$3, $0}}' $WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.sig5x10e-6.GEMMA.sorted.txt \
> $WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.sig5x10e-6.GEMMA.chr.txt

# awk 'BEGIN {FS=OFS="\t"} {print $1, $2, $4, $6, $7, $8, $9, $10, $15}' Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.sig5x10e-6.GEMMA.chr.txt > $WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.sig5x10e-6.GEMMA.mod.txt

INFILE_sig6=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.sig5x10e-6.GEMMA.chr.txt


locuszoom \
--metal $INFILE_sig6 \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--markercol MarkerName \
--pvalcol p_lrt \
--chr 4 \
--start 186493166 \
--end   186972368 \
--add-refsnps "rs56235904" \
--add-refsnps "rs72700110"

# plot from http://locuszoom.sph.umich.edu/genform.php?type=yourdata


# use the full statistic summary dataset, maybe too much noise? can't find correct signal
INFILE=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.txt

cat $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumalphaCarotene.covar2.lmm.assoc.txt > $INFILE
tail -n +2 $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_serumcarotenoid.covar2.lmm.assoc.txt >> $INFILE
tail -n +2 $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumcryptoxanthin.covar2.lmm.assoc.txt >> $INFILE
tail -n +2 $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumlutein_zeaxanthin.covar2.lmm.assoc.txt >> $INFILE
tail -n +2 $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_beta_Carotene.covar2.lmm.assoc.txt >> $INFILE
tail -n +2 $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_Lycopene.covar2.lmm.assoc.txt >> $INFILE
tail -n +2 $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar2.lmm.assoc.txt >> $INFILE

# sort by 1st and 3rd column
(head -n 1 $INFILE && tail -n +2 $INFILE | sort -k1,1 -k3,3n) > $WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.sorted.txt

# make MarkerNames as the first column in the format of chr1:ps
awk 'BEGIN {FS=OFS="\t"} {if(NR==1) {print "MarkerName", $0} else {print "chr"$1":"$3, $0}}' $WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.sorted.txt \
> $WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.chr.txt

# awk 'BEGIN{FS=OFS="\t"} {temp = $1; $1 = $2; $2 = temp; print}' Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.txt > Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.swapped.txt
INFILE=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.covar2.lmm.assoc.chr.txt

locuszoom \
--metal $INFILE \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--markercol MarkerName \
--pvalcol p_lrt \
--chr 4 \
--start 186493166 \
--end   186972368

############################################################ 2024-05 ##################################################
# use the full statistic summary dataset for each phenotype

cp $WORKDIR/Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.*.covar2.lmm.assoc.txt .

for file in $(ls ${PROJECT_DIR}/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.*.covar2.lmm.assoc.txt); do
fname=$(basename $file)
sortedfile="$WORKDIR/locuszoom_dir/${fname%.txt}.sorted.txt"
outfile="$WORKDIR/locuszoom_dir/${fname%.txt}.chr.txt"
# sort by 1st and 3rd column
(head -n 1 $file && tail -n +2 $file | sort -k1,1 -k3,3n | awk '!seen[$0]++' | sed '$d') > $sortedfile
# make MarkerNames as the first column in the format of chr1:ps
awk 'BEGIN {FS=OFS="\t"} {if(NR==1) {print "MarkerName", $0} else {print "chr"$1":"$3, $0}}' $sortedfile > $outfile
done

# plot from http://locuszoom.sph.umich.edu/genform.php?type=yourdata

INFILE_1=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumalphaCarotene.covar2.lmm.assoc.chr.txt
INFILE_2=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_serumcarotenoid.covar2.lmm.assoc.chr.txt
INFILE_3=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumcryptoxanthin.covar2.lmm.assoc.chr.txt
INFILE_4=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_Serumlutein_zeaxanthin.covar2.lmm.assoc.chr.txt
INFILE_5=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_beta_Carotene.covar2.lmm.assoc.chr.txt
INFILE_6=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.log2_SerumTotal_Lycopene.covar2.lmm.assoc.chr.txt
INFILE_7=$WORKDIR/locuszoom_dir/Merged_MIS_Rsq03_SNPClean_SampleClean.skincarotenoid.covar2.lmm.assoc.chr.txt

locuszoom \
--metal $INFILE_3 \
--build hg19 --source 1000G_March2012 \
--pop AMR --pop ASN --pop AFR --pop EUR \
--gwas-cat whole-cat_significant-only \
--markercol MarkerName \
--pvalcol p_lrt \
--refgene RNU6-9 \
--flank 250kb 

