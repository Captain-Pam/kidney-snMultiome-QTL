#!/usr/bin/env bash
# Purpose: wrapper script for preparing caQTL peak matrices for individual-level MESC.
# Input:
#   - one cell type name as the first positional argument, or ALL
# Output:
#   - 13_mesc/1_peak_matrix/{celltype}.mesc_peak_matrix.tsv.gz
# Example:
#   bash 3_mesc_indiv/1_prepare_inputs/run_1_1_prepare_peak_matrix_for_mesc_indiv.sh TAL
#   bash 3_mesc_indiv/1_prepare_inputs/run_1_1_prepare_peak_matrix_for_mesc_indiv.sh ALL

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/caqtl"
RSCRIPT="${MESC_RSCRIPT}"
CELLTYPE="${1:-ALL}"

if [[ "${CELLTYPE}" == "ALL" ]]; then
  "${RSCRIPT}" "${ROOT_CODE_DIR}/3_mesc_indiv/1_prepare_inputs/1_1_prepare_peak_matrix_for_mesc_indiv.R" --all
else
  "${RSCRIPT}" "${ROOT_CODE_DIR}/3_mesc_indiv/1_prepare_inputs/1_1_prepare_peak_matrix_for_mesc_indiv.R" --celltype "${CELLTYPE}"
fi
