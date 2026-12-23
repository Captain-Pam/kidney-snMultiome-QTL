#!/usr/bin/env bash
#SBATCH --job-name=caqtl_peak_bed
#SBATCH --account=your-account
#SBATCH --partition=your-partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --array=1-12%12
#SBATCH --output=3_mesc_indiv/logs/1_prepare_inputs/1_0_prepare_mesc_peak_bed_%A_%a.out
#SBATCH --error=3_mesc_indiv/logs/1_prepare_inputs/1_0_prepare_mesc_peak_bed_%A_%a.err

# Purpose: submit all cell types for caQTL MESC peak BED preparation.
# Input:
#   - SLURM array task id spanning all configured cell types
# Output:
#   - 13_mesc/0_peak_bed/{celltype}.mesc_peak.bed.gz
#   - 13_mesc/0_peak_bed/peak_bed_summary.tsv
# Example:
#   sbatch 3_mesc_indiv/1_prepare_inputs/run_1_0_1_prepare_mesc_peak_bed_all.sh

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/caqtl"
PYTHON="${MESC_PYTHON3}"
CELLTYPES_FILE="${ROOT_CODE_DIR}/3_mesc_indiv/0_config/celltypes.txt"
TASK_ID="${SLURM_ARRAY_TASK_ID:?Need SLURM_ARRAY_TASK_ID}"
CELLTYPE="$(sed -n "${TASK_ID}p" "${CELLTYPES_FILE}")"

if [[ -z "${CELLTYPE}" ]]; then
  echo "Error: no cell type resolved for task ${TASK_ID}" >&2
  exit 1
fi

"${PYTHON}" "${ROOT_CODE_DIR}/3_mesc_indiv/1_prepare_inputs/1_0_prepare_mesc_peak_bed.py" --celltype "${CELLTYPE}"
