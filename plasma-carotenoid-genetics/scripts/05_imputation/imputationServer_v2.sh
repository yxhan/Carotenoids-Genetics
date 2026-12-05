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
# NOTE: originally run in an interactive HPC session (sinteractive --mem=32g --cpus-per-task=8 --time=24:00:00); request equivalent resources on your system.

# 0. Ref: https://imputationserver.readthedocs.io/en/latest/prepare-your-data/

# 1. directories and paths
IMPDIR=${PROJECT_DIR}/Imputation
name=RAW_DATA 

cd $IMPDIR

# 2. data for imputation
# 2.1 copy the input file / data for imputation
cp ../PLINK_output_v4/$name.bed $IMPDIR/data
cp ../PLINK_output_v4/$name.bim $IMPDIR/data
cp ../PLINK_output_v4/$name.fam $IMPDIR/data

# 2.2 prepare the supporting files following: https://imputationserver.readthedocs.io/en/latest/prepare-your-data/
mkdir supporting_files
cd supporting_files

wget http://www.well.ox.ac.uk/~wrayner/tools/HRC-1000G-check-bim-v4.2.7.zip
wget ftp://ngs.sanger.ac.uk/production/hrc/HRC.r1-1/HRC.r1-1.GRCh37.wgs.mac5.sites.tab.gz

unzip HRC-1000G-check-bim-v4.2.7.zip
gunzip HRC.r1-1.GRCh37.wgs.mac5.sites.tab.gz

# 2.3 Create a frequency file
module load plink
cd $IMPDIR/data 
plink --freq --bfile RAW_DATA --out RAW_DATA

# 2.4 Script to check plink .bim files against HRC/1000G for strand, id names, positions, alleles, ref/alt assignment
perl ../supporting_files/HRC-1000G-check-bim.pl \
-b RAW_DATA.bim -f RAW_DATA.frq -r \
../supporting_files/HRC.r1-1.GRCh37.wgs.mac5.sites.tab -h

perl HRC-1000G-check-bim.pl -b <bim file> -f <freq-file> -r HRC.r1-1.GRCh37.wgs.mac5.sites.tab -h

# 2.5 clean up and split by chr
sh Run-plink.sh

# 2.6 Create vcf using vcfCooker
# git clone vcfCooker to ${TOOLS_DIR}: git clone https://github.com/statgen/gotcloud.git
# 2.6.1 prepare vcfCooker
----------------------------------------
# NOTE: originally run in an interactive HPC session (sinteractive ); request equivalent resources on your system.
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
${TOOLS_DIR}/gotcloud/src/bin/vcfCooker --in-bfile RAW_DATA-updated-chr1 --ref $REFHG19 --out RAW_DATA-updated-chr1_test --write-vcf

# for all of the chr
for i in $(seq 1 23); do 
echo "${TOOLS_DIR}/gotcloud/src/bin/vcfCooker \
--in-bfile $IMPDIR/data/${name}-updated-chr${i} \
--ref $REFHG19 \
--out $IMPDIR/data/${name}-updated-chr${i}_clean \
--write-vcf" 
done >> ./scripts/05_vcfCooker.swarm

swarm --file ./scripts/05_vcfCooker.swarm -t 2 -g 4 --time=4:00:00

# 2.7 remove "chr" prefix as the Imputation Server set with chr for hg38 and without chr for hg19
# test for one file
(grep ^"#" RAW_DATA-updated-chr22_clean.vcf; grep -v ^"#" RAW_DATA-updated-chr22_clean.vcf | sed 's:^chr::ig' | sort -k1,1n -k2,2n) | bgzip -c > RAW_DATA-updated-chr22_clean_test.vcf.gz

for i in $(seq 1 23); do
echo "(grep ^\"\#\" $IMPDIR/data/${name}-updated-chr${i}_clean.vcf; \
grep -v ^\"\#\" $IMPDIR/data/${name}-updated-chr${i}_clean.vcf | sed 's:^chr::ig' | sort -k1,1n -k2,2n) | \
bgzip -c > $IMPDIR/data/${name}-updated-chr${i}_clean.vcf.gz"
done >> ./scripts/06_sortzipVCF.swarm

swarm --file ./scripts/06_sortzipVCF.swarm -t 2 -g 4 --time=4:00:00

# 2.8 checkVCF
# test on one chr
/usr/bin/python ${TOOLS_DIR}/checkVCF/checkVCF.py -r ${TOOLS_DIR}/checkVCF/hs37d5.fa \
-o ${PROJECT_DIR}/Imputation/data/RAW_DATA-updated-chr1_test  ${PROJECT_DIR}/Imputation/data/RAW_DATA-updated-chr1_test.vcf.gz

# for all files
for i in $(seq 1 23); do 
echo "/usr/bin/python ${TOOLS_DIR}/checkVCF/checkVCF.py \
-r ${TOOLS_DIR}/checkVCF/hs37d5.fa \
-o $IMPDIR/data/${name}-updated-chr${i}_clean $IMPDIR/data/${name}-updated-chr${i}_clean.vcf.gz" 
done >> ./scripts/07_checkVCF.swarm

swarm --file ./scripts/07_checkVCF.swarm -t 2 -g 4 --time=4:00:00


# 2.9 zip vcf, ref: https://www.biostars.org/p/59492/

module load bcftools

for i in $(seq 1 23); do 
echo "bgzip -c $IMPDIR/data/${name}-updated-chr${i}_clean.vcf > $IMPDIR/data/${name}-updated-chr${i}_clean.vcf.gz
tabix -p vcf $IMPDIR/data/${name}-updated-chr${i}_clean.vcf.gz" 
done >> ./scripts/09_zipVCF.swarm

swarm --file ./scripts/09_zipVCF.swarm -t 2 -g 4 --time=4:00:00

# 3. submit to the imputation server and download after receive the email
# https://imputation.biodatacatalyst.nhlbi.nih.gov/#!
# https://imputationserver.sph.umich.edu/

mkdir ./output/TOPMed
cd ./output/TOPMed
curl -sL "<DOWNLOAD_LINK_FROM_IMPUTATION_SERVER_EMAIL>" | bash
curl -sL "<DOWNLOAD_LINK_FROM_IMPUTATION_SERVER_EMAIL>" | bash
curl -sL "<DOWNLOAD_LINK_FROM_IMPUTATION_SERVER_EMAIL>" | bash
curl -sL "<DOWNLOAD_LINK_FROM_IMPUTATION_SERVER_EMAIL>" | bash

mkdir log_file
mv *log log_file/

mkdir .output/MIS
cd .output/MIS
curl -sL "<DOWNLOAD_LINK_FROM_IMPUTATION_SERVER_EMAIL>" | bash
curl -sL "<DOWNLOAD_LINK_FROM_IMPUTATION_SERVER_EMAIL>" | bash
curl -sL "<DOWNLOAD_LINK_FROM_IMPUTATION_SERVER_EMAIL>" | bash

mkdir log_file
mv *log log_file/

# 4. data processing
cd ./output/TOPMed
for i in $(seq 1 22); do unzip chr_${i}.zip; done


cd .output/MIS
for i in $(seq 1 22); do unzip chr_${i}.zip; done


# Move forward to imputationServerDataQC.sh for QC
