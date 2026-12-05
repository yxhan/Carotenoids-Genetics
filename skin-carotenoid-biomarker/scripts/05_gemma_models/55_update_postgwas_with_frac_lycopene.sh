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
SUPDIR=${SUPDIR:-${PROJECT_DIR}/supporting_files/skin_models_gemma}
PCSET=${1:-pc3}
SCOPE=${2:-full203}
BASE_PREFIX=${3:-skin_base_203_${PCSET}}
OUT_SUBDIR=${4:-postgwas_quant_${BASE_PREFIX}_frac}
TOP_N=${5:-10}
P_THRESHOLD=${6:-1e-5}
WINDOW_KB=${7:-1000}
LEAD_FILE=${8:-AUTO}
PLOT_OUT_SUBDIR=${9:-03_plots_from_tables}
LABEL_MODE=${10:-lead_label}
TOP_N_PLOT=${11:-NA}

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)

if [[ "$LEAD_FILE" == "AUTO" ]]; then
  cand1="${RUN_DIR}/postgwas_quant_${BASE_PREFIX}/tables/lead_snps_selected.tsv"
  cand2="${RUN_DIR}/postgwas_quant_${BASE_PREFIX}/02_quantitative/tables/lead_snps_selected.tsv"
  if [[ -f "$cand1" ]]; then
    LEAD_FILE="$cand1"
  elif [[ -f "$cand2" ]]; then
    LEAD_FILE="$cand2"
  else
    echo "[ERROR] Could not find lead_snps_selected.tsv in either:" >&2
    echo "  $cand1" >&2
    echo "  $cand2" >&2
    exit 1
  fi
fi

# Keep the same lead SNPs selected from the original base-model follow-up.
Rscript "${SCRIPT_DIR}/55_postgwas_quantitative_followup_v2.R" \
  "${RUN_DIR}" "${SUPDIR}" "${PCSET}" "${SCOPE}" "${BASE_PREFIX}" "${OUT_SUBDIR}/02_quantitative" \
  p_wald "${TOP_N}" "${P_THRESHOLD}" "${WINDOW_KB}" "${LEAD_FILE}"

QUANT_DIR="${RUN_DIR}/${OUT_SUBDIR}/02_quantitative"
Rscript "${SCRIPT_DIR}/18_plot_postgwas_from_tables_v2.R" \
  "${QUANT_DIR}" "${PLOT_OUT_SUBDIR}" "${TOP_N_PLOT}" "${LABEL_MODE}"
