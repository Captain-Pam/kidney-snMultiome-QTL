#!/usr/bin/env bash
# Purpose: run one official MESC `--compute-expscore-indiv` task for one caQTL
# peak phenotype matrix and one chromosome.
# Input:
#   - the first positional argument is the cell type name
#   - the second positional argument is one autosomal chromosome number (1-22)
# Output:
#   - 13_mesc/3_expscore_indiv/4_expscore_by_celltype/{celltype}/{chr}/{celltype}.{chr}.*
# Example:
#   bash 3_mesc_indiv/2_per_celltype_mesc/2_1_run_expscore_indiv_mesc.sh TAL 1
#   FORCE_MODE=FORCE bash 3_mesc_indiv/2_per_celltype_mesc/2_1_run_expscore_indiv_mesc.sh TAL 1

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

CELLTYPE="${1:?Need cell type as the first positional argument}"
CHR="${2:?Need chromosome as the second positional argument}"

if ! [[ "${CHR}" =~ ^[0-9]+$ ]] || (( CHR < 1 || CHR > 22 )); then
  echo "Error: chromosome must be an integer from 1 to 22" >&2
  exit 1
fi

PYTHON_BIN="${MESC_PYTHON}"
RUN_MESC="${MESC_DIR}/run_mesc.py"
GCTA_BIN="${MESC_DIR}/gcta_nr_robust"

DEFAULT_RESULT_ROOT="${MESC_CAQTL_DIR}/13_mesc"
RESULT_ROOT="${RESULT_ROOT_OVERRIDE:-${DEFAULT_RESULT_ROOT}}"
TMP_ROOT="${MESC_TMP_DIR}/mesc_expscore_indiv_caqtl"

EXP_MATRIX_DIR="${EXP_MATRIX_DIR_OVERRIDE:-${RESULT_ROOT}/1_peak_matrix}"
COVAR_ROOT="${COVAR_ROOT_OVERRIDE:-${DEFAULT_RESULT_ROOT}/2_covariates}"
EXP_MATRIX="${EXP_MATRIX_DIR}/${CELLTYPE}.mesc_peak_matrix.tsv.gz"
COVAR_FILE="${COVAR_ROOT}/${CELLTYPE}.mesc_covariates.txt"
EXP_PREFIX="${MESC_EQTL_DIR}/13_mesc/3_expscore_indiv/3_genotype_rsid_by_chr/3_final_QCed.rsid.chr${CHR}"
GENO_PREFIX="${MESC_PANEL_DIR}/hg38/EUR_ref_rsid/chr${CHR}"
OUT_PREFIX_PATTERN="${RESULT_ROOT}/3_expscore_indiv/4_expscore_by_celltype/${CELLTYPE}/@/${CELLTYPE}"
OUT_PREFIX="${OUT_PREFIX_PATTERN//@/${CHR}}"
TMP_DIR="${TMP_ROOT}/${CELLTYPE}/chr${CHR}"

mkdir -p "$(dirname "${OUT_PREFIX}")" "${TMP_DIR}"

if [[ -f "${OUT_PREFIX}.${CHR}.expscore.gz" && "${FORCE_MODE:-}" != "FORCE" ]]; then
  echo "Output already exists for ${CELLTYPE} chr${CHR}; skipping"
  exit 0
fi

"${PYTHON_BIN}" "${RUN_MESC}" \
  --compute-expscore-indiv \
  --plink-path "${PLINK_BIN}" \
  --gcta-path "${GCTA_BIN}" \
  --expression-matrix "${EXP_MATRIX}" \
  --columns 1,2,3,4 \
  --exp-bfile "${EXP_PREFIX}" \
  --geno-bfile "${GENO_PREFIX}" \
  --chr "${CHR}" \
  --covariates "${COVAR_FILE}" \
  --tmp "${TMP_DIR}" \
  --out "${OUT_PREFIX}"
