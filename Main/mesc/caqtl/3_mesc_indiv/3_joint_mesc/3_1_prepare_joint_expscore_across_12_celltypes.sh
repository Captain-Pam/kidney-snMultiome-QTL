#!/usr/bin/env bash
# Purpose: build one chromosome of joint kidney expscore annotations for caQTL by calling the official
# MESC `meta_analyze_weights.py` interface across the 12 existing per-cell-type outputs.
# Input:
#   - the first positional argument is the chromosome number
# Output:
#   - one joint `.expscore.gz`, `.gannot.gz`, `.G`, `.ave_h2cis`, and summary TSV under
#     13_mesc/4_h2med/3_joint_expscore_by_group/kidney_12celltypes/{chr}
# Example:
#   bash 3_mesc_indiv/3_joint_mesc/3_1_prepare_joint_expscore_across_12_celltypes.sh 1

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

CHR="${1:?Need chromosome number as the first positional argument}"

ROOT_CODE_DIR="${MESC_CODE_DIR}/caqtl"
R_BIN="${MESC_RSCRIPT}"
PYTHON_BIN="${MESC_PYTHON}"
META_ANALYZE_SCRIPT="${MESC_DIR}/meta_analyze_weights.py"
RESULT_ROOT="${MESC_CAQTL_DIR}/13_mesc"
GROUP_LABEL="${GROUP_LABEL:-kidney_12celltypes}"
RESULT_ROOT="${RESULT_ROOT_OVERRIDE:-${RESULT_ROOT}}"
DEFAULT_CELLTYPES_FILE="${ROOT_CODE_DIR}/3_mesc_indiv/0_config/celltypes.txt"
CELLTYPES_FILE="${CELLTYPES_FILE_OVERRIDE:-${DEFAULT_CELLTYPES_FILE}}"
DEFAULT_EXPSCORE_ROOT="${RESULT_ROOT}/3_expscore_indiv/4_expscore_by_celltype"
EXPSCORE_ROOT="${EXPSCORE_ROOT_OVERRIDE:-${DEFAULT_EXPSCORE_ROOT}}"

OUT_ROOT="${RESULT_ROOT}/4_h2med/3_joint_expscore_by_group"
GENO_BFILE_ROOT="${MESC_PANEL_DIR}/hg38/EUR_ref_rsid"
OUT_CHR_DIR="${OUT_ROOT}/${GROUP_LABEL}/${CHR}"
OUT_PREFIX="${OUT_CHR_DIR}/${GROUP_LABEL}"
TMP_PREFIX_FILE="$(mktemp "/tmp/${GROUP_LABEL}.caqtl.${CHR}.input_prefixes.XXXXXX.txt")"

trap 'rm -f "${TMP_PREFIX_FILE}"' EXIT

mkdir -p "${OUT_CHR_DIR}"

if [[ -f "${OUT_PREFIX}.${CHR}.expscore.gz" && "${FORCE_MODE:-}" != "FORCE" ]]; then
  echo "Output already exists for ${GROUP_LABEL} chr${CHR}; skipping"
  exit 0
fi

while IFS= read -r celltype; do
  [[ -z "${celltype}" ]] && continue
  prefix="${EXPSCORE_ROOT}/${celltype}/${CHR}/${celltype}"
  test -f "${prefix}.${CHR}.lasso"
  test -f "${prefix}.${CHR}.hsq"
  printf '%s\n' "${prefix}" >> "${TMP_PREFIX_FILE}"
done < "${CELLTYPES_FILE}"

"${PYTHON_BIN}" "${META_ANALYZE_SCRIPT}" \
  --input-prefixes "${TMP_PREFIX_FILE}" \
  --bfile "${GENO_BFILE_ROOT}/chr${CHR}" \
  --chr "${CHR}" \
  --out "${OUT_PREFIX}"

"${R_BIN}" "${ROOT_CODE_DIR}/3_mesc_indiv/3_joint_mesc/3_1_prepare_joint_expscore_across_12_celltypes.R" \
  --chr "${CHR}" \
  --group-label "${GROUP_LABEL}" \
  --celltypes-file "${CELLTYPES_FILE}" \
  --expscore-root "${EXPSCORE_ROOT}" \
  --out-prefix "${OUT_PREFIX}"
