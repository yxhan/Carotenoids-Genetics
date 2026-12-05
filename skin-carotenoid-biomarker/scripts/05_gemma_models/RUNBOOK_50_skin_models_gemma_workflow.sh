#! /bin/bash

# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---

# README_gemma_workflow_v2.md
cd ${PROJECT_DIR}/Imputation
# NOTE: originally run in an interactive HPC session (sinteractive --mem=100g --cpus-per-task=24 --time=12:00:00); request equivalent resources on your system.

### 1. Generate phenotypes, phenotype-bearing `.fam` files, covariate files, and manifests
Rscript 50_generate_gemma_inputs_from_meta.R

### 2. Run the PC-set comparison
# bash 51_run_gemma_pcset_test.sh
sbatch --cpus-per-task=24 --mem=80g --gres=lscratch:100 --time=36:00:00 ./scripts/51_run_gemma_pcset_test.sh

### 3. Compare `skin_base_core207_pc3` versus `skin_base_core207_pc6` (and optionally the plasma mirrors) using QQ plots, lambda, and lead-locus stability.
sbatch \
  --cpus-per-task=24 \
  --mem=80g \
  --gres=lscratch:100 \
  --time=36:00:00 \
  --export=ALL,RUN_DIR=${PROJECT_DIR}/Imputation/skin_models_gemma \
  -o ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/plot_%j.out \
  -e ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/plot_%j.err \
  ../scripts/52_run_plot_gemma_all_models.sh pc3 scan all plots_pcset_scan

sbatch \
  --cpus-per-task=24 \
  --mem=80g \
  --gres=lscratch:100 \
  --time=36:00:00 \
  --export=ALL,RUN_DIR=${PROJECT_DIR}/Imputation/skin_models_gemma \
  -o ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/plot_%j.out \
  -e ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/plot_%j.err \
  ../scripts/52_run_plot_gemma_all_models.sh pc6 scan all plots_pcset_scan

# Skin
# LRT: 1.026 for PC3 vs 1.044 for PC6
# Score: 1.021 for PC3 vs 1.036 for PC6
# Wald: 0.978 for PC3 vs 0.975 for PC6
# Plasma
# LRT: 1.041 for PC3 vs 1.056 for PC6
# Score: 1.036 for PC3 vs 1.051 for PC6
# Wald: 0.987 for PC3 vs 0.991 for PC6

# So the pattern is:

# PC3 already controls structure well
# adding C4-C6 does not improve calibration
# if anything, PC6 slightly increases inflation in LRT/Score

  sbatch \
  --cpus-per-task=4 \
  --mem=20g \
  --time=4:00:00 \
  --export=ALL,RUN_DIR=${PROJECT_DIR}/Imputation/skin_models_gemma \
  -o ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/compare_%j.out \
  -e ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/compare_%j.err \
  ../scripts/53_run_compare_pcset_gemma.sh

# or run without wrapper .sh
  sbatch \
  --cpus-per-task=4 \
  --mem=20g \
  --time=4:00:00 \
  -o ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/compare_%j.out \
  -e ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/compare_%j.err \
  --wrap='module load R; Rscript ../scripts/53_compare_pcset_gemma.R ${PROJECT_DIR}/Imputation/skin_models_gemma skin_base_core207_pc3 skin_base_core207_pc6 p_wald ${PROJECT_DIR}/Imputation/skin_models_gemma/plots_pcset_compare PC3 PC6'

### 4. Run the full model set after locking `pc3`
sbatch \
  --cpus-per-task=4 \
  --mem=80g \
  --gres=lscratch:100 \
  --time=36:00:00 \
  --export=ALL,IMPDIR=${PROJECT_DIR}/Imputation,OUTDIR=${PROJECT_DIR}/Imputation/skin_models_gemma,SUPDIR=${PROJECT_DIR}/supporting_files/skin_models_gemma \
  -o ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/gemma_%j.out \
  -e ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/gemma_%j.err \
  ../scripts/54_run_imputation_association_MIS_skincarotenoid_gemma.sh pc3 all 4

### 5. visulization
sbatch \
  --cpus-per-task=24 \
  --mem=80g \
  --gres=lscratch:100 \
  --time=36:00:00 \
  --export=ALL,RUN_DIR=${PROJECT_DIR}/Imputation/skin_models_gemma \
  -o ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/plot_%j.out \
  -e ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/plot_%j.err \
  ../scripts/52_run_plot_gemma_all_models.sh pc3 all all plots_pc3_all

# Post-GWAS quantitative follow-up

# Scripts
# - 55_consolidate_gemma_results.R
# - 56_postgwas_quantitative_followup.R
# - 56_run_postgwas_quantitative_followup.sh

# consolidate all GEMMA association files into one compressed table
Rscript ../scripts/55_consolidate_gemma_results.R \
${PROJECT_DIR}/Imputation/skin_models_gemma \
${PROJECT_DIR}/supporting_files/skin_models_gemma \
pc3 all postgwas_consolidated_pc3_all

# Outputs from 55_consolidate_gemma_results.R
# - gemma_all_models_<pcset>_<scope>.tsv.gz
# - tables/gemma_model_summary.tsv
# - tables/gemma_best_model_per_test.tsv

# run the quantitative follow-up on the comparable 203-person ladder
Rscript ../scripts/56_postgwas_quantitative_followup.R \
${PROJECT_DIR}/Imputation/skin_models_gemma \
${PROJECT_DIR}/supporting_files/skin_models_gemma \
pc3 full203 skin_base_203_pc3 postgwas_quant_skin_base_203_pc3 \
p_wald 10 1e-5 1000 NA

# or run both steps through the wrapper
# bash run_postgwas_quantitative_followup.sh pc3 full203 skin_base_203_pc3 postgwas_quant_skin_base_203_pc3 10 1e-5 1000
module load R
Rscript ../scripts/56_postgwas_quantitative_followup.R \
  ${PROJECT_DIR}/Imputation/skin_models_gemma \
  ${PROJECT_DIR}/supporting_files/skin_models_gemma \
  pc3 full203 skin_base_203_pc3 postgwas_quant_skin_base_203_pc3 \
  p_wald 10 1e-5 1000 NA

# better way to submit jobs
sbatch \
  --cpus-per-task=4 \
  --mem=40g \
  --time=12:00:00 \
  --export=ALL,RUN_DIR=${PROJECT_DIR}/Imputation/skin_models_gemma,SUPDIR=${PROJECT_DIR}/supporting_files/skin_models_gemma \
  -o ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/postgwas_%j.out \
  -e ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/postgwas_%j.err \
  ../scripts/56_run_postgwas_quantitative_followup.sh pc3 full203 skin_base_203_pc3 postgwas_quant_skin_base_203_pc3 10 1e-5 1000

# Outputs from 56_postgwas_quantitative_followup.R
# - tables/lead_snps_selected.tsv
# - tables/lead_snps_all_models.tsv
# - tables/lead_snps_attenuation_matrix.tsv
# - tables/skin_vs_plasma_standardized_effects.tsv
# - heatmap/lead_snps_attenuation_heatmap.pdf
# - forestplots_png/lead_snps_forestplots_all.pdf
# - scatter/skin_vs_plasma_standardized_effects.pdf

# Notes
# - Lead SNPs are selected from the base model by p-value and pruned by a 1 Mb window. This is a locus-window approach, not LD clumping.
# - To use a custom lead-SNP list, pass a file with a first column named rs as the final argument to 17_postgwas_quantitative_followup.R.


# Composition-adjusted sensitivity model adding plasma lycopene fraction on the comparable 203-person ladder subset.
sbatch ${PROJECT_DIR}/scripts/54_run_gemma_frac_lycopene_models_full203.sbatch

# rerun the quantitative follow-up to extend the heatmap and forest plots with the same lead SNP set:
sbatch \
  --cpus-per-task=4 \
  --mem=24g \
  --time=08:00:00 \
  --export=ALL,RUN_DIR=${PROJECT_DIR}/Imputation/skin_models_gemma,SUPDIR=${PROJECT_DIR}/supporting_files/skin_models_gemma \
  -o ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/postgwas_frac_%j.out \
  -e ${PROJECT_DIR}/Imputation/skin_models_gemma/logs/postgwas_frac_%j.err \
  ${PROJECT_DIR}/scripts/55_update_postgwas_with_frac_lycopene.sh \
  pc3 full203 skin_base_203_pc3 postgwas_quant_skin_base_203_pc3_frac 10 1e-5 1000 AUTO 03_plots_from_tables lead_label NA

  sbatch ${PROJECT_DIR}/scripts/55_update_postgwas_with_frac_lycopene.sbatch
