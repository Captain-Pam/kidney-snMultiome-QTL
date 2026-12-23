#!/usr/bin/env bash
# Purpose: build one chromosome of joint kidney expscore annotations by calling the official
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

ROOT_CODE_DIR="${MESC_CODE_DIR}/eqtl"
R_BIN="${MESC_RSCRIPT}"
PYTHON_BIN="${MESC_PYTHON}"
META_ANALYZE_SCRIPT="${MESC_DIR}/meta_analyze_weights.py"
RESULT_ROOT="${MESC_EQTL_DIR}/13_mesc"
# Output folder label for the joint analysis line.
GROUP_LABEL="${GROUP_LABEL:-kidney_12celltypes}"
CELLTYPES_FILE="${ROOT_CODE_DIR}/3_mesc_indiv/0_config/celltypes.txt"
# Root containing the per-cell-type expscore outputs produced in step 3.3.
EXPSCORE_ROOT="${RESULT_ROOT}/3_expscore_indiv/4_expscore_by_celltype"

OUT_ROOT="${RESULT_ROOT}/4_h2med/3_joint_expscore_by_group"
GENO_BFILE_ROOT="${MESC_PANEL_DIR}/hg38/EUR_ref_rsid"
OUT_CHR_DIR="${OUT_ROOT}/${GROUP_LABEL}/${CHR}"
OUT_PREFIX="${OUT_CHR_DIR}/${GROUP_LABEL}"
TMP_PREFIX_FILE="$(mktemp "/tmp/${GROUP_LABEL}.${CHR}.input_prefixes.XXXXXX.txt")"

# Always remove the temporary prefix manifest, even if the run fails midway.
trap 'rm -f "${TMP_PREFIX_FILE}"' EXIT

mkdir -p "${OUT_CHR_DIR}"

# Allow forced regeneration when upstream logic changes; otherwise skip finished chromosomes.
if [[ -f "${OUT_PREFIX}.${CHR}.expscore.gz" && "${FORCE_MODE:-}" != "FORCE" ]]; then
  echo "Output already exists for ${GROUP_LABEL} chr${CHR}; skipping"
  exit 0
fi

# The official MESC joint interface expects a text file listing one per-condition prefix
# per line. For each listed prefix, the script will read:
#   {prefix}.{CHR}.lasso
#   {prefix}.{CHR}.hsq
while IFS= read -r celltype; do
  [[ -z "${celltype}" ]] && continue
  prefix="${EXPSCORE_ROOT}/${celltype}/${CHR}/${celltype}"
  test -f "${prefix}.${CHR}.lasso"
  test -f "${prefix}.${CHR}.hsq"
  printf '%s\n' "${prefix}" >> "${TMP_PREFIX_FILE}"
done < "${CELLTYPES_FILE}"

# Run the official MESC multi-condition meta-analysis across the existing
# per-cell-type weights and h2cis estimates. This step creates one joint:
#   .hsq, .gannot.gz, .G, .ave_h2cis, .expscore.gz
"${PYTHON_BIN}" "${META_ANALYZE_SCRIPT}" \
  --input-prefixes "${TMP_PREFIX_FILE}" \
  --bfile "${GENO_BFILE_ROOT}/chr${CHR}" \
  --chr "${CHR}" \
  --out "${OUT_PREFIX}"

# Run an explicit R-side QC pass so each chromosome also has a compact summary table
# and the workflow stops if the joint output structure is unexpected.
"${R_BIN}" "${ROOT_CODE_DIR}/3_mesc_indiv/3_joint_mesc/3_1_prepare_joint_expscore_across_12_celltypes.R" \
  --chr "${CHR}" \
  --group-label "${GROUP_LABEL}" \
  --celltypes-file "${CELLTYPES_FILE}" \
  --expscore-root "${EXPSCORE_ROOT}" \
  --out-prefix "${OUT_PREFIX}"
