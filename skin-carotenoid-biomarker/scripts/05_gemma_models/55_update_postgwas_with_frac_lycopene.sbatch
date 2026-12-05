#!/bin/bash

#SBATCH --cpus-per-task=4
#SBATCH --mem=24g
#SBATCH --time=08:00:00
#SBATCH --output=logs/postgwas_frac_%j.out
#SBATCH --error=logs/postgwas_frac_%j.err
# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---

set -euo pipefail
module load R

export RUN_DIR=${RUN_DIR:-${PROJECT_DIR}/Imputation/skin_models_gemma}
export SUPDIR=${SUPDIR:-${PROJECT_DIR}/supporting_files/skin_models_gemma}

bash ${PROJECT_DIR}/scripts/55_update_postgwas_with_frac_lycopene.sh pc3 full203 skin_base_203_pc3 postgwas_quant_skin_base_203_pc3_frac 10 1e-5 1000 AUTO 03_plots_from_tables lead_label NA
