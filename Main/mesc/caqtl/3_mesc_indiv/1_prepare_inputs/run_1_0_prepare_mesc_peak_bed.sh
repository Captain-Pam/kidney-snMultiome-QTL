#!/usr/bin/env bash
#SBATCH --job-name=caqtl_peak_bed
#SBATCH --account=your-account
#SBATCH --partition=your-partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --array=1-12
#SBATCH --output=3_mesc_indiv/logs/1_prepare_inputs/1_0_prepare_mesc_peak_bed_%A_%a.out
#SBATCH --error=3_mesc_indiv/logs/1_prepare_inputs/1_0_prepare_mesc_peak_bed_%A_%a.err

# Purpose: submit one caQTL normalized peak BED preparation task per cell type.
# Input:
#   - optional environment variables:
#       CELLTYPES_FILE_OVERRIDE
#       OUTDIR
#       MODE
#       SAMPLE_FRAC_THRESHOLD
#       COUNT_THRESHOLD
#       CPM_THRESHOLD
# Output:
#   - one normalized peak BED per cell type under the selected output directory
# Example:
#   sbatch 3_mesc_indiv/1_prepare_inputs/run_1_0_prepare_mesc_peak_bed.sh
#   sbatch --array=1-4 --export=ALL,CELLTYPES_FILE_OVERRIDE=...,OUTDIR=...,COUNT_THRESHOLD=10,CPM_THRESHOLD=0.8 \
#     3_mesc_indiv/1_prepare_inputs/run_1_0_prepare_mesc_peak_bed.sh

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/caqtl"
DEFAULT_PYTHON_BIN="${MESC_PYTHON3}"
PYTHON_BIN="${PYTHON_BIN_OVERRIDE:-${DEFAULT_PYTHON_BIN}}"
SCRIPT_PATH="${ROOT_CODE_DIR}/3_mesc_indiv/1_prepare_inputs/1_0_prepare_mesc_peak_bed.py"
DEFAULT_CELLTYPES_FILE="${ROOT_CODE_DIR}/3_mesc_indiv/0_config/celltypes.txt"

CELLTYPES_FILE="${CELLTYPES_FILE_OVERRIDE:-${DEFAULT_CELLTYPES_FILE}}"
TASK_ID="${SLURM_ARRAY_TASK_ID:?Need SLURM_ARRAY_TASK_ID}"
CELLTYPE="$(sed -n "${TASK_ID}p" "${CELLTYPES_FILE}")"

if [[ -z "${CELLTYPE}" ]]; then
  echo "Error: no cell type resolved for task ${TASK_ID}" >&2
  exit 1
fi

CMD=(
  "${PYTHON_BIN}" "${SCRIPT_PATH}"
  --celltype "${CELLTYPE}"
)

if [[ -n "${OUTDIR:-}" ]]; then
  CMD+=(--outdir "${OUTDIR}")
fi
if [[ -n "${MODE:-}" ]]; then
  CMD+=(--mode "${MODE}")
fi
if [[ -n "${SAMPLE_FRAC_THRESHOLD:-}" ]]; then
  CMD+=(--sample-frac-threshold "${SAMPLE_FRAC_THRESHOLD}")
fi
if [[ -n "${COUNT_THRESHOLD:-}" ]]; then
  CMD+=(--count-threshold "${COUNT_THRESHOLD}")
fi
if [[ -n "${CPM_THRESHOLD:-}" ]]; then
  CMD+=(--cpm-threshold "${CPM_THRESHOLD}")
fi

printf 'Running:'
printf ' %q' "${CMD[@]}"
printf '\n'
"${CMD[@]}"
