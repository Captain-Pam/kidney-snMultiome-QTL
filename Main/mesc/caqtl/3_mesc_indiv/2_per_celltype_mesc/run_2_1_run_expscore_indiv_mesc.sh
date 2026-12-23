#!/usr/bin/env bash
#SBATCH --job-name=caqtl_mesc_exps
#SBATCH --account=your-account
#SBATCH --partition=your-partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --array=1-264%80
#SBATCH --output=3_mesc_indiv/logs/2_per_celltype_mesc/2_1_run_expscore_indiv_%A_%a.out
#SBATCH --error=3_mesc_indiv/logs/2_per_celltype_mesc/2_1_run_expscore_indiv_%A_%a.err

# Purpose: submit all `celltype x chromosome` caQTL individual-level MESC
# expression-score jobs.
# Input:
#   - SLURM array task id spanning 12 cell types x 22 autosomes
# Output:
#   - chromosome-level MESC expression-score files under
#     13_mesc/3_expscore_indiv/4_expscore_by_celltype
# Example:
#   sbatch 3_mesc_indiv/2_per_celltype_mesc/run_2_1_run_expscore_indiv_mesc.sh
#   sbatch --export=ALL,FORCE_MODE=FORCE 3_mesc_indiv/2_per_celltype_mesc/run_2_1_run_expscore_indiv_mesc.sh

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/caqtl"
DEFAULT_CELLTYPES_FILE="${ROOT_CODE_DIR}/3_mesc_indiv/0_config/celltypes.txt"
CELLTYPES_FILE="${CELLTYPES_FILE_OVERRIDE:-${DEFAULT_CELLTYPES_FILE}}"
TASK_ID="${SLURM_ARRAY_TASK_ID:?Need SLURM_ARRAY_TASK_ID}"

TASKS_PER_CELLTYPE=22
CELLTYPE_INDEX=$(( (TASK_ID - 1) / TASKS_PER_CELLTYPE + 1 ))
CHR=$(( (TASK_ID - 1) % TASKS_PER_CELLTYPE + 1 ))
CELLTYPE="$(sed -n "${CELLTYPE_INDEX}p" "${CELLTYPES_FILE}")"

if [[ -z "${CELLTYPE}" ]]; then
  echo "Error: no cell type resolved for task ${TASK_ID}" >&2
  exit 1
fi

bash "${ROOT_CODE_DIR}/3_mesc_indiv/2_per_celltype_mesc/2_1_run_expscore_indiv_mesc.sh" "${CELLTYPE}" "${CHR}"
