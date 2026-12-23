#!/usr/bin/env bash
# Purpose: run one official MESC `--h2med` task for one cell type using one
# prepared GWAS `.sumstats.gz` file and the chromosome-split caQTL expression scores.
# Input:
#   - the first positional argument is the cell type name
#   - the second positional argument is the GWAS `.sumstats.gz` file
# Output:
#   - 13_mesc/4_h2med/2_h2med_by_celltype/{trait}/{celltype}/{trait}.{celltype}.*
# Example:
#   bash 3_mesc_indiv/2_per_celltype_mesc/2_2_run_h2med_mesc.sh TAL \
#     ${MESC_LDSC_DIR}/sumstats/trait_one.sumstats.gz
#   FORCE_MODE=FORCE bash 3_mesc_indiv/2_per_celltype_mesc/2_2_run_h2med_mesc.sh TAL \
#     ${MESC_LDSC_DIR}/sumstats/trait_one.sumstats.gz

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

CELLTYPE="${1:?Need cell type as the first positional argument}"
GWAS_SUMSTATS="${2:?Need GWAS .sumstats.gz as the second positional argument}"

PYTHON_BIN="${MESC_PYTHON}"
RUN_MESC="${MESC_DIR}/run_mesc.py"

MESC_DATA_DIR="${MESC_DIR}/data"
DEFAULT_RESULT_ROOT="${MESC_CAQTL_DIR}/13_mesc"
RESULT_ROOT="${RESULT_ROOT_OVERRIDE:-${DEFAULT_RESULT_ROOT}}"

TRAIT_LABEL="$(basename "${GWAS_SUMSTATS}" .sumstats.gz)"
EXP_CHR_PREFIX="${RESULT_ROOT}/3_expscore_indiv/4_expscore_by_celltype/${CELLTYPE}/@/${CELLTYPE}.@"
REF_LD_CHR_PREFIX="${MESC_DATA_DIR}/baselineLD_v2.0_pruned/baselineLD."
W_LD_CHR_PREFIX="${MESC_DATA_DIR}/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."
FRQFILE_CHR_PREFIX="${MESC_DATA_DIR}/frq_common/1000G.EUR.QC."
OUT_DIR="${RESULT_ROOT}/4_h2med/2_h2med_by_celltype/${TRAIT_LABEL}/${CELLTYPE}"
OUT_PREFIX="${OUT_DIR}/${TRAIT_LABEL}.${CELLTYPE}"

mkdir -p "${OUT_DIR}"

if [[ -f "${OUT_PREFIX}.all.h2med" && "${FORCE_MODE:-}" != "FORCE" ]]; then
  echo "Output already exists for ${TRAIT_LABEL} ${CELLTYPE}; skipping"
  exit 0
fi

"${PYTHON_BIN}" "${RUN_MESC}" \
  --h2med "${GWAS_SUMSTATS}" \
  --exp-chr "${EXP_CHR_PREFIX}" \
  --ref-ld-chr "${REF_LD_CHR_PREFIX}" \
  --w-ld-chr "${W_LD_CHR_PREFIX}" \
  --frqfile-chr "${FRQFILE_CHR_PREFIX}" \
  --out "${OUT_PREFIX}"
