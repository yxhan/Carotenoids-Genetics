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
module load GEMMA
module load plink/1.9.0-beta4.4

IMPDIR=${IMPDIR:-${PROJECT_DIR}/Imputation}
SUPDIR=${SUPDIR:-${PROJECT_DIR}/supporting_files/skin_models_gemma}
OUTDIR=${OUTDIR:-${IMPDIR}/skin_models_gemma}
SERVER=${SERVER:-MIS}
BASE_BFILE=${BASE_BFILE:-${IMPDIR}/plinkout/${SERVER}/Merged_${SERVER}_Rsq03_SNPClean_SampleClean}
PLINKDIR=${PLINKDIR:-${OUTDIR}/plink_subsets}
PCSET=${1:-pc3}
MAXJOBS=${2:-2}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PREP_R="${SCRIPT_DIR}/54_prepare_frac_lycopene_models_full203.R"

mkdir -p "${OUTDIR}" "${OUTDIR}/logs" "${PLINKDIR}"
cd "${OUTDIR}"

Rscript "${PREP_R}" "${SUPDIR}" "${PCSET}"

prepare_subset () {
  local label="$1"
  local keep_file="$2"
  local fam_file="$3"
  local outprefix="${PLINKDIR}/${label}"

  if [ ! -f "${outprefix}.bed" ]; then
    plink --bfile "${BASE_BFILE}" --keep "${keep_file}" --make-bed --out "${outprefix}"
  fi
  cp "${fam_file}" "${outprefix}.fam"
}

prepare_subset full203 "${SUPDIR}/keep_full203.txt" "${SUPDIR}/fam_full203.gemma.fam"

K_PREFIX=full203_gk2
K_FILE="${OUTDIR}/output/${K_PREFIX}.sXX.txt"
if [ ! -f "${K_FILE}" ]; then
  gemma -bfile "${PLINKDIR}/full203" -gk 2 -o "${K_PREFIX}"
fi

MANIFEST="${SUPDIR}/manifest_full203_frac_lycopene_${PCSET}.tsv"
[ ! -f "${MANIFEST}" ] && { echo "Manifest not found: ${MANIFEST}" >&2; exit 1; }

while IFS=$'\t' read -r model subset phenotype_n covariate_file output_prefix; do
  [ "${model}" = "model" ] && continue
  [ -z "${model}" ] && continue

  gemma -bfile "${PLINKDIR}/full203" -n "${phenotype_n}" \
    -c "${covariate_file}" -k "${K_FILE}" -lmm 4 -o "${output_prefix}" \
    > "${OUTDIR}/logs/${output_prefix}.stdout.log" 2> "${OUTDIR}/logs/${output_prefix}.stderr.log" &

  while [ "$(jobs -r | wc -l)" -ge "${MAXJOBS}" ]; do
    sleep 2
  done
done < "${MANIFEST}"
wait

echo "Finished frac_lycopene full203 GEMMA models for PCSET=${PCSET}."
echo "Outputs: ${OUTDIR}/output/skin_frac_lycopene_203_${PCSET}.assoc.txt"
echo "         ${OUTDIR}/output/skin_plasma_frac_lycopene_203_${PCSET}.assoc.txt"
