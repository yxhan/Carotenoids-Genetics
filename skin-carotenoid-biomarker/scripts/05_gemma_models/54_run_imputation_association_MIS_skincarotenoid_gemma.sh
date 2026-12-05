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

IMPDIR=${IMPDIR:-${PROJECT_DIR}/Imputation}
SERVER=${SERVER:-MIS}
BASE_BFILE=${BASE_BFILE:-${IMPDIR}/plinkout/${SERVER}/Merged_${SERVER}_Rsq03_SNPClean_SampleClean}
SUPDIR=${SUPDIR:-${IMPDIR}/supporting_files/skin_models_gemma}
OUTDIR=${OUTDIR:-${IMPDIR}/skin_models_gemma}
PLINKDIR=${PLINKDIR:-${OUTDIR}/plink_subsets}

PCSET=${1:-pc3}      # pc3 or pc6
SCOPE=${2:-all}      # all, core207, full203
MAXJOBS=${3:-4}

mkdir -p "${OUTDIR}" "${OUTDIR}/logs" "${PLINKDIR}"
cd "${OUTDIR}"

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

prepare_subset core207 "${SUPDIR}/keep_core207.txt" "${SUPDIR}/fam_core207.gemma.fam"
prepare_subset full203 "${SUPDIR}/keep_full203.txt" "${SUPDIR}/fam_full203.gemma.fam"

CORE_K_PREFIX=core207_gk2
FULL_K_PREFIX=full203_gk2
CORE_K_FILE="${OUTDIR}/output/${CORE_K_PREFIX}.sXX.txt"
FULL_K_FILE="${OUTDIR}/output/${FULL_K_PREFIX}.sXX.txt"

if [ ! -f "${CORE_K_FILE}" ]; then
  gemma -bfile "${PLINKDIR}/core207" -gk 2 -o "${CORE_K_PREFIX}"
fi
if [ ! -f "${FULL_K_FILE}" ]; then
  gemma -bfile "${PLINKDIR}/full203" -gk 2 -o "${FULL_K_PREFIX}"
fi

run_manifest () {
  local manifest="$1"
  [ ! -f "${manifest}" ] && { echo "Manifest not found: ${manifest}" >&2; exit 1; }

  while IFS=$'\t' read -r model subset phenotype_n covariate_file output_prefix; do
    [ "${model}" = "model" ] && continue
    [ -z "${model}" ] && continue

    local bfile kfile
    case "${subset}" in
      core207)
        bfile="${PLINKDIR}/core207"
        kfile="${CORE_K_FILE}"
        ;;
      full203)
        bfile="${PLINKDIR}/full203"
        kfile="${FULL_K_FILE}"
        ;;
      *)
        echo "Unknown subset label in manifest: ${subset}" >&2
        exit 1
        ;;
    esac

    gemma -bfile "${bfile}" -n "${phenotype_n}" \
      -c "${covariate_file}" -k "${kfile}" -lmm 4 -o "${output_prefix}" \
      > "${OUTDIR}/logs/${output_prefix}.stdout.log" 2> "${OUTDIR}/logs/${output_prefix}.stderr.log" &

    while [ "$(jobs -r | wc -l)" -ge "${MAXJOBS}" ]; do
      sleep 2
    done
  done < "${manifest}"
  wait
}

case "${SCOPE}" in
  core207)
    run_manifest "${SUPDIR}/manifest_core207_${PCSET}.tsv"
    ;;
  full203)
    run_manifest "${SUPDIR}/manifest_full203_${PCSET}.tsv"
    ;;
  all)
    run_manifest "${SUPDIR}/manifest_core207_${PCSET}.tsv"
    run_manifest "${SUPDIR}/manifest_full203_${PCSET}.tsv"
    ;;
  *)
    echo "SCOPE must be one of: all, core207, full203" >&2
    exit 1
    ;;
esac

echo "GEMMA association runs finished for PCSET=${PCSET}, SCOPE=${SCOPE}."
