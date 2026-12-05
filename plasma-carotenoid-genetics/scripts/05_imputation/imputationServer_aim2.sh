#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---

#### mode and modules
# NOTE: originally run in an interactive HPC session (sinteractive --mem=100g --cpus-per-task=8 --time 24:00:00); request equivalent resources on your system.
module load plink/1.9.0-beta4.4
module load perl/5.34
module load bcftools

# directories and paths
WORKDIR=${PROJECT_DIR}
cd $WORKDIR
mkdir Imputation_aim2

IMPDIR=${PROJECT_DIR}/Imputation_aim2
name=RAW_DATA_A2

cd $IMPDIR
mkdir data

# 1. data pre-processing
# done by getQCbyPLINK.sh

# 2. data for imputation
# 2.1 copy the input file / data for imputation
cp $WORKDIR/PLINK_output_aim2/$name.bed $IMPDIR/data
cp $WORKDIR/PLINK_output_aim2/$name.bim $IMPDIR/data
cp $WORKDIR/PLINK_output_aim2/$name.fam $IMPDIR/data

# 2.2 prepare the supporting files - use the one works for last time
mkdir supporting_files
cd supporting_files

# cp $WORKDIR/Imputation/supporting_files/HRC-1000G-check-bim.pl .
# cp $WORKDIR/Imputation/supporting_files/HRC-1000G-check-bim-v4.2.7.zip . 
# cp $WORKDIR//Imputation/supporting_files/HRC.r1-1.GRCh37.wgs.mac5.sites.tab .

wget http://www.well.ox.ac.uk/~wrayner/tools/HRC-1000G-check-bim-v4.2.7.zip
wget ftp://ngs.sanger.ac.uk/production/hrc/HRC.r1-1/HRC.r1-1.GRCh37.wgs.mac5.sites.tab.gz

unzip HRC-1000G-check-bim-v4.2.7.zip
gunzip HRC.r1-1.GRCh37.wgs.mac5.sites.tab.gz

# 2.3 Create a frequency file
cd $IMPDIR/data 
plink \
--freq \
--bfile RAW_DATA_A2 \
--out RAW_DATA_A2

# 2.4 Script to check plink .bim files against HRC/1000G for strand, id names, positions, alleles, ref/alt assignment
perl ../supporting_files/HRC-1000G-check-bim.pl \
-b RAW_DATA_A2.bim -f RAW_DATA_A2.frq -r \
../supporting_files/HRC.r1-1.GRCh37.wgs.mac5.sites.tab -h

# 2.5 clean up and split by chr
sh Run-plink.sh

# 2.6 Create vcf using vcfCooker
# git clone vcfCooker to ${TOOLS_DIR}: git clone https://github.com/statgen/gotcloud.git
# 2.6.1 prepare vcfCooker
----------------------------------------
cd /data/$USER
cd gotcloud/src
module load cmake
make
cd bin
./vcfCooker --help
----------------------------------------
cd ${TOOLS_DIR}/
git clone https://github.com/statgen/gotcloud.git
cd gotcloud/src
module load cmake
make
cd bin
pwd

# tool path
${TOOLS_DIR}/gotcloud/src/bin/vcfCooker

cd $IMPDIR/data 

# 2.6.2 copy genome.fa file from /fdb/igenome so it can be indexed
cd ${REF_DIR}
mkdir hg19
cd hg19
cp /fdb/igenomes/Homo_sapiens/UCSC/hg19/Sequence/WholeGenomeFasta/genome.fa .
REFHG19=${REF_DIR}/hg19/genome.fa
 
# 2.6.3
# test on one chr
${TOOLS_DIR}/gotcloud/src/bin/vcfCooker --in-bfile RAW_DATA_A2-updated-chr1 --ref $REFHG19 --out RAW_DATA_A2-updated-chr1_test --write-vcf

# for all of the chr
for i in $(seq 1 23); do 
echo "${TOOLS_DIR}/gotcloud/src/bin/vcfCooker \
--in-bfile $IMPDIR/data/${name}-updated-chr${i} \
--ref $REFHG19 \
--out $IMPDIR/data/${name}-updated-chr${i}_clean \
--write-vcf" 
done >> ../../scripts/05_vcfCooker_aim2.swarm

swarm --file ./scripts/05_vcfCooker_aim2.swarm -t 4 -g 8 --time=8:00:00

# 2.7 remove "chr" prefix as the Imputation Server set with chr for hg38 and without chr for hg19
# test for one file
(grep ^"#" RAW_DATA_A2-updated-chr1_clean.vcf; grep -v ^"#" RAW_DATA_A2-updated-chr1_clean.vcf | sed 's:^chr::ig' | sort -k1,1n -k2,2n) | bgzip -c > RAW_DATA_A2-updated-chr1_clean_test.vcf.gz

for i in $(seq 1 23); do
echo "(grep ^\"#\" $IMPDIR/data/${name}-updated-chr${i}_clean.vcf; \
grep -v ^\"#\" $IMPDIR/data/${name}-updated-chr${i}_clean.vcf | sed 's:^chr::ig' | sort -k1,1n -k2,2n) | \
bgzip -c > $IMPDIR/data/${name}-updated-chr${i}_clean.vcf.gz"
done >> ./scripts/06_sortzipVCF_aim2.swarm

# swarm --file ./scripts/06_sortzipVCF_aim2.swarm -t 4 -g 8 --time=4:00:00 # error with EOF, run the cmd directly on the terminal

# 2.8 checkVCF
# test on one chr
# module load python/2.7 - central install is not supported anymore from Biowulf
# follow the instauction to do the local installation: https://hpc.nih.gov/docs/diy_installation/conda.html
cd ${CONDA_DIR}
#wget https://github.com/conda-forge/miniforge/releases/tag/23.1.0-2/Mambaforge-23.1.0-2-Linux-x86_64.sh
#bash Mambaforge-23.1.0-2-Linux-x86_64.sh -p ${CONDA_DIR} -b # not working because no sudo authority

conda create --name py2 python=2.7 # following https://docs.anaconda.com/free/anaconda/configurations/switch-environment/
conda activate py2 

# conda search anaconda 
# # Name                       Version           Build  Channel 
# anaconda                       5.2.0          py27_3  pkgs/main
# anaconda                       5.3.1          py27_0  pkgs/main
# conda create -n py2 Python=2.7 anaconda==5.2.0 -y
# conda activate py2

# replace the previous python /usr/bin/python with the newly installed ${CONDA_DIR}/envs/py2/bin/python
${CONDA_DIR}/envs/py2/bin/python ${TOOLS_DIR}/checkVCF/checkVCF.py -r ${TOOLS_DIR}/checkVCF/hs37d5.fa \
-o ${PROJECT_DIR}/Imputation_aim2/data/RAW_DATA_A2-updated-chr1_test  ${PROJECT_DIR}/Imputation_aim2/data/RAW_DATA_A2-updated-chr1_clean_test.vcf.gz

# for all files
for i in $(seq 1 23); do 
echo "${CONDA_DIR}/envs/py2/bin/python ${TOOLS_DIR}/checkVCF/checkVCF.py \
-r ${TOOLS_DIR}/checkVCF/hs37d5.fa \
-o $IMPDIR/data/${name}-updated-chr${i}_clean $IMPDIR/data/${name}-updated-chr${i}_clean.vcf.gz" 
done >> ./scripts/07_checkVCF_aim2.swarm

swarm --file ./scripts/07_checkVCF_aim2.swarm -t 4 -g 8 --time=4:00:00

# 2.9 zip vcf, ref: https://www.biostars.org/p/59492/
for i in $(seq 1 23); do 
echo "bgzip -c $IMPDIR/data/${name}-updated-chr${i}_clean.vcf > $IMPDIR/data/${name}-updated-chr${i}_clean.vcf.gz
tabix -p vcf $IMPDIR/data/${name}-updated-chr${i}_clean.vcf.gz" 
done >> ./scripts/09_zipVCF_aim2.swarm

swarm --file ./scripts/09_zipVCF_aim2.swarm -t 4 -g 8 --time=4:00:00

# 3. submit to the imputation server and download after receive the email. Unzip the files and move to QC step.
# https://imputation.biodatacatalyst.nhlbi.nih.gov/#!
# https://imputationserver.sph.umich.edu/


# download the data 
cd Imputation_aim2/
mkdir output
cd output
mkdir MIS
cd MIS

curl -sL "<DOWNLOAD_LINK_FROM_IMPUTATION_SERVER_EMAIL>" | bash
curl -sL "<DOWNLOAD_LINK_FROM_IMPUTATION_SERVER_EMAIL>" | bash

mkdir log_files
cd log_files
curl -sL "<DOWNLOAD_LINK_FROM_IMPUTATION_SERVER_EMAIL>" | bash

for i in $(seq 1 22); do unzip chr_${i}.zip; done
# NOTE: imputation results are encrypted; use the password emailed by the imputation server (e.g. export IMPUTATION_PASSWORD=...; unzip -P "$IMPUTATION_PASSWORD" ...). Never commit it.
