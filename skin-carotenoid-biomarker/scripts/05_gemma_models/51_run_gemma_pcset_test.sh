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

module load GEMMA
module load plink/1.9.0-beta4.4

WORKDIR=${WORKDIR:-${PROJECT_DIR}}
IMPDIR=${IMPDIR:-${PROJECT_DIR}/Imputation}
SERVER=${SERVER:-MIS}
BASE_BFILE=${BASE_BFILE:-${IMPDIR}/plinkout/${SERVER}/Merged_${SERVER}_Rsq03_SNPClean_SampleClean}
SUPDIR=${SUPDIR:-${IMPDIR}/supporting_files/skin_models_gemma}
OUTDIR=${OUTDIR:-${IMPDIR}/skin_models_gemma}
PLINKDIR=${PLINKDIR:-${OUTDIR}/plink_subsets}

mkdir -p "${OUTDIR}" "${OUTDIR}/logs" "${PLINKDIR}"
cd "${OUTDIR}"

# Prepare the 207-person core subset once, then replace the .fam with the phenotype-bearing file.
if [ ! -f "${PLINKDIR}/core207.bed" ]; then
  plink --bfile "${BASE_BFILE}" --keep "${SUPDIR}/keep_core207.txt" --make-bed --out "${PLINKDIR}/core207"
fi
cp "${SUPDIR}/fam_core207.gemma.fam" "${PLINKDIR}/core207.fam"

KIN_PREFIX=core207_gk2
KIN_FILE="${OUTDIR}/output/${KIN_PREFIX}.sXX.txt"
if [ ! -f "${KIN_FILE}" ]; then
  gemma -bfile "${PLINKDIR}/core207" -gk 2 -o "${KIN_PREFIX}"
fi

# n 1 = skin, n 2 = log2 plasma, n 3 = discordance in fam_core207.gemma.fam
# Primary PC-set decision uses the skin phenotype.
gemma -bfile "${PLINKDIR}/core207" -n 1 \
  -c "${SUPDIR}/covar_pc3_core207_base.gemma.txt" \
  -k "${KIN_FILE}" -lmm 4 -o skin_base_core207_pc3 \
  > "${OUTDIR}/logs/skin_base_core207_pc3.stdout.log" 2> "${OUTDIR}/logs/skin_base_core207_pc3.stderr.log"

gemma -bfile "${PLINKDIR}/core207" -n 1 \
  -c "${SUPDIR}/covar_pc6_core207_base.gemma.txt" \
  -k "${KIN_FILE}" -lmm 4 -o skin_base_core207_pc6 \
  > "${OUTDIR}/logs/skin_base_core207_pc6.stdout.log" 2> "${OUTDIR}/logs/skin_base_core207_pc6.stderr.log"

# Optional plasma mirror of the PC-set test for additional reassurance.
gemma -bfile "${PLINKDIR}/core207" -n 2 \
  -c "${SUPDIR}/covar_pc3_core207_base.gemma.txt" \
  -k "${KIN_FILE}" -lmm 4 -o plasma_base_core207_pc3 \
  > "${OUTDIR}/logs/plasma_base_core207_pc3.stdout.log" 2> "${OUTDIR}/logs/plasma_base_core207_pc3.stderr.log"

gemma -bfile "${PLINKDIR}/core207" -n 2 \
  -c "${SUPDIR}/covar_pc6_core207_base.gemma.txt" \
  -k "${KIN_FILE}" -lmm 4 -o plasma_base_core207_pc6 \
  > "${OUTDIR}/logs/plasma_base_core207_pc6.stdout.log" 2> "${OUTDIR}/logs/plasma_base_core207_pc6.stderr.log"

echo "PC-set testing finished. Compare skin_base_core207_pc3 vs skin_base_core207_pc6 (and plasma mirrors if desired)."
