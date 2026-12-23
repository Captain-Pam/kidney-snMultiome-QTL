#!/usr/bin/env bash
#SBATCH --job-name=caqtl_mesc_h2med
#SBATCH --account=your-account
#SBATCH --partition=your-partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --array=1-12
#SBATCH --output=3_mesc_indiv/logs/2_per_celltype_mesc/2_2_run_h2med_mesc_%A_%a.out
#SBATCH --error=3_mesc_indiv/logs/2_per_celltype_mesc/2_2_run_h2med_mesc_%A_%a.err

# Purpose: submit one caQTL MESC `--h2med` job per cell type for one prepared
# GWAS `.sumstats.gz`.
# Input:
#   - optional environment variable `GWAS_SUMSTATS`
# Output:
#   - one `all.h2med` and one `categories.h2med` result per cell type
# Example:
#   sbatch 3_mesc_indiv/2_per_celltype_mesc/run_2_2_run_h2med_mesc.sh

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/caqtl"
DEFAULT_CELLTYPES_FILE="${ROOT_CODE_DIR}/3_mesc_indiv/0_config/celltypes.txt"
CELLTYPES_FILE="${CELLTYPES_FILE_OVERRIDE:-${DEFAULT_CELLTYPES_FILE}}"
TASK_ID="${SLURM_ARRAY_TASK_ID:?Need SLURM_ARRAY_TASK_ID}"
DEFAULT_GWAS_SUMSTATS="${MESC_LDSC_DIR}/sumstats/trait_one.sumstats.gz"

CELLTYPE="$(sed -n "${TASK_ID}p" "${CELLTYPES_FILE}")"
GWAS_SUMSTATS="${GWAS_SUMSTATS:-${DEFAULT_GWAS_SUMSTATS}}"

if [[ -z "${CELLTYPE}" ]]; then
  echo "Error: no cell type resolved for task ${TASK_ID}" >&2
  exit 1
fi

bash "${ROOT_CODE_DIR}/3_mesc_indiv/2_per_celltype_mesc/2_2_run_h2med_mesc.sh" "${CELLTYPE}" "${GWAS_SUMSTATS}"
