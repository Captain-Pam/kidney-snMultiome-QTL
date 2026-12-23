#!/usr/bin/env bash
#SBATCH --job-name=mesc_joint_expscore
#SBATCH --account=your-account
#SBATCH --partition=your-partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --array=1-22
#SBATCH --output=3_mesc_indiv/logs/3_joint_mesc/3_1_prepare_joint_expscore_%A_%a.out
#SBATCH --error=3_mesc_indiv/logs/3_joint_mesc/3_1_prepare_joint_expscore_%A_%a.err

# Purpose: submit one chromosome-split joint expscore preparation job per autosome for the
# kidney_12celltypes joint MESC analysis line.
# Input:
#   - optional environment variable `GROUP_LABEL`
# Output:
#   - one Slurm array job that writes chr1-22 joint expscore inputs
# Example:
#   sbatch 3_mesc_indiv/3_joint_mesc/run_3_1_prepare_joint_expscore_across_12_celltypes.sh

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/eqtl"
CHR="${SLURM_ARRAY_TASK_ID:?Need SLURM_ARRAY_TASK_ID}"

bash "${ROOT_CODE_DIR}/3_mesc_indiv/3_joint_mesc/3_1_prepare_joint_expscore_across_12_celltypes.sh" "${CHR}"
