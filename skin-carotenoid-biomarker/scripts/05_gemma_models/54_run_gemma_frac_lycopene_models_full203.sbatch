#!/bin/bash

#SBATCH --cpus-per-task=2
#SBATCH --mem=40g
#SBATCH --gres=lscratch:50
#SBATCH --time=12:00:00
#SBATCH -o logs/frac_lycopene_%j.out
#SBATCH -e logs/frac_lycopene_%j.err
# --- portability bootstrap (added for public release; see config/config.sh.example) ---
if [ -z "${REPO_ROOT:-}" ]; then
  _d="$(cd "$(dirname "${BASH_SOURCE[0]:-$0}")" 2>/dev/null && pwd)"
  while [ -n "$_d" ] && [ "$_d" != "/" ] && [ ! -f "$_d/config/config.sh" ]; do _d="$(dirname "$_d")"; done
  REPO_ROOT="$_d"
fi
[ -f "${REPO_ROOT}/config/config.sh" ] && . "${REPO_ROOT}/config/config.sh"
# --- end bootstrap ---

set -euo pipefail

export IMPDIR=${IMPDIR:-${PROJECT_DIR}/Imputation}
export SUPDIR=${SUPDIR:-${PROJECT_DIR}/supporting_files/skin_models_gemma}
export OUTDIR=${OUTDIR:-${PROJECT_DIR}/Imputation/skin_models_gemma}

bash ${PROJECT_DIR}/scripts/54_run_gemma_frac_lycopene_models_full203.sh pc3 2
