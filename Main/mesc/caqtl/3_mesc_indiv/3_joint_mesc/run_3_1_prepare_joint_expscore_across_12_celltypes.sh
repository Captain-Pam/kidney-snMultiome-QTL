#!/usr/bin/env bash
#SBATCH --job-name=caqtl_joint_expscore
#SBATCH --account=your-account
#SBATCH --partition=your-partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --array=1-22%22
#SBATCH --output=3_mesc_indiv/logs/3_joint_mesc/3_1_prepare_joint_expscore_%A_%a.out
#SBATCH --error=3_mesc_indiv/logs/3_joint_mesc/3_1_prepare_joint_expscore_%A_%a.err

# Purpose: submit one chromosome of caQTL joint kidney_12celltypes expscore generation.
# Input:
#   - optional environment variable `FORCE_MODE`
# Output:
#   - one chromosome of joint `.expscore.gz`, `.gannot.gz`, `.G`, `.ave_h2cis`, and summary TSV
# Example:
#   sbatch 3_mesc_indiv/3_joint_mesc/run_3_1_prepare_joint_expscore_across_12_celltypes.sh

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/caqtl"
CHR="${SLURM_ARRAY_TASK_ID:?SLURM_ARRAY_TASK_ID is required}"

bash "${ROOT_CODE_DIR}/3_mesc_indiv/3_joint_mesc/3_1_prepare_joint_expscore_across_12_celltypes.sh" "${CHR}"
