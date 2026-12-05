#!/bin/bash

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

RUN_DIR=${RUN_DIR:-${PROJECT_DIR}/Imputation/skin_models_gemma}
SUPDIR=${SUPDIR:-${PROJECT_DIR}/Imputation/supporting_files/skin_models_gemma}
PCSET=${1:-pc3}
SCOPE=${2:-all}
TESTS=${3:-p_wald}
OUTSUB=${4:-plots_${PCSET}_${SCOPE}}

Rscript ${PROJECT_DIR}/scripts/52_plot_gemma_all_models.R \
  "${RUN_DIR}" "${SUPDIR}" "${PCSET}" "${SCOPE}" "${TESTS}" "${OUTSUB}"
