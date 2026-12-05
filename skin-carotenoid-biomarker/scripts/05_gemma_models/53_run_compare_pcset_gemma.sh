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
RUN_DIR=${RUN_DIR:-${PROJECT_DIR}/Imputation/skin_models_gemma/plots_pcset_scan}
OUTDIR=${OUTDIR:-${RUN_DIR}/plots_pcset_compare}
META_CSV=${META_CSV:-}
Rscript ${PROJECT_DIR}/scripts/53_compare_pcset_gemma.R \
  "${RUN_DIR}" \
  "skin_base_core207_pc3" \
  "skin_base_core207_pc6" \
  "p_wald" \
  "${OUTDIR}" \
  "PC3" \
  "PC6" \
  "${META_CSV}"
