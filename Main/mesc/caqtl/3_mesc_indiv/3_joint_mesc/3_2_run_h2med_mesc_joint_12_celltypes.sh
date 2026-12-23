#!/usr/bin/env bash
# Purpose: run one official MESC `--h2med` task for the caQTL joint kidney_12celltypes annotation set
# using one prepared GWAS `.sumstats.gz`.
# Input:
#   - the first positional argument is the GWAS `.sumstats.gz` file
# Output:
#   - one joint `all.h2med` and one joint `categories.h2med` result under
#     13_mesc/4_h2med/4_h2med_joint_groups/{trait}/kidney_12celltypes/
# Example:
#   bash 3_mesc_indiv/3_joint_mesc/3_2_run_h2med_mesc_joint_12_celltypes.sh \
#     ${MESC_LDSC_DIR}/sumstats/trait_one.sumstats.gz

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

GWAS_SUMSTATS="${1:?Need GWAS .sumstats.gz as the first positional argument}"

PYTHON_BIN="${MESC_PYTHON}"
RUN_MESC="${MESC_DIR}/run_mesc.py"
MESC_DATA_DIR="${MESC_DIR}/data"
RESULT_ROOT="${MESC_CAQTL_DIR}/13_mesc"
RESULT_ROOT="${RESULT_ROOT_OVERRIDE:-${RESULT_ROOT}}"
GROUP_LABEL="${GROUP_LABEL:-kidney_12celltypes}"

TRAIT_LABEL="$(basename "${GWAS_SUMSTATS}" .sumstats.gz)"
EXP_CHR_PREFIX="${RESULT_ROOT}/4_h2med/3_joint_expscore_by_group/${GROUP_LABEL}/@/${GROUP_LABEL}.@"
REF_LD_CHR_PREFIX="${MESC_DATA_DIR}/baselineLD_v2.0_pruned/baselineLD."
W_LD_CHR_PREFIX="${MESC_DATA_DIR}/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."
FRQFILE_CHR_PREFIX="${MESC_DATA_DIR}/frq_common/1000G.EUR.QC."
OUT_DIR="${RESULT_ROOT}/4_h2med/4_h2med_joint_groups/${TRAIT_LABEL}/${GROUP_LABEL}"
OUT_PREFIX="${OUT_DIR}/${TRAIT_LABEL}.${GROUP_LABEL}"

mkdir -p "${OUT_DIR}"

if [[ -f "${OUT_PREFIX}.all.h2med" && "${FORCE_MODE:-}" != "FORCE" ]]; then
  echo "Output already exists for ${TRAIT_LABEL} ${GROUP_LABEL}; skipping"
  exit 0
fi

"${PYTHON_BIN}" "${RUN_MESC}" \
  --h2med "${GWAS_SUMSTATS}" \
  --exp-chr "${EXP_CHR_PREFIX}" \
  --ref-ld-chr "${REF_LD_CHR_PREFIX}" \
  --w-ld-chr "${W_LD_CHR_PREFIX}" \
  --frqfile-chr "${FRQFILE_CHR_PREFIX}" \
  --out "${OUT_PREFIX}"
