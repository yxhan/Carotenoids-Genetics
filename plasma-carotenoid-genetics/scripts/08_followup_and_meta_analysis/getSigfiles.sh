#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---

WORKDIR=${PROJECT_DIR}
cd $WORKDIR

# genotyping data
# plink
grep lambda PLINK_output_v4_runAll/*log > PLINK_output_v4_runAll/CarotenoidsGWAS_SNPClean_SampleClean.PLINK.gif.txt
cat PLINK_output_v4_runAll/*PLINK.sig.txt > PLINK_output_v4_runAll/CarotenoidsGWAS_SNPClean_SampleClean.PLINK.sig.txt

# gemma
cat output/*sig* > output/CarotenoidsGWAS_SNPClean_SampleClean.GEMMA.sig.txt
cat output/*gif* > output/CarotenoidsGWAS_SNPClean_SampleClean.GEMMA.gif.txt

# imputed data
# plink
cat Imputation/plinkout/MIS/*PLINK.sig.txt > Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.PLINK.sig.txt
cat Imputation/plinkout/TOPMed/*PLINK.sig.txt > Imputation/plinkout/MIS/Merged_TOPMed_Rsq03_SNPClean_SampleClean.PLINK.sig.txt

grep lambda Imputation/plinkout/MIS/*log > Imputation/plinkout/MIS/Merged_MIS_Rsq03_SNPClean_SampleClean.PLINK.gif.txt
grep lambda Imputation/plinkout/TOPMed/*log > Imputation/plinkout/TOPMed/Merged_TOPMed_Rsq03_SNPClean_SampleClean.PLINK.gif.txt

# gemma
cat Imputation/output/*MIS*sig* > Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.GEMMA.sig.txt
cat Imputation/output/*TOPMed*sig* > Imputation/output/Merged_TOPMed_Rsq03_SNPClean_SampleClean.GEMMA.sig.txt

cat Imputation/output/*MIS*gif* > Imputation/output/Merged_MIS_Rsq03_SNPClean_SampleClean.GEMMA.gif.txt
cat Imputation/output/*TOPMed*gif* > Imputation/output/Merged_TOPMed_Rsq03_SNPClean_SampleClean.GEMMA.gif.txt

# copy onto thes Mac
pwd=${CAROT_WORKDIR}/results








