#!/usr/bin/env bash
#SBATCH --job-name=mesc_rsidgeno
#SBATCH --partition=your-partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=16G
#SBATCH --time=08:00:00
#SBATCH --array=1-22
#SBATCH --output=3_mesc_indiv/logs/1_prepare_inputs/1_4_prepare_study_rsid_genotype_%A_%a.out
#SBATCH --error=3_mesc_indiv/logs/1_prepare_inputs/1_4_prepare_study_rsid_genotype_%A_%a.err

# Purpose: submit chromosome-specific rsID update and PLINK renaming jobs for individual-level MESC.
# Input:
#   - SLURM array task id 1-22
# Output:
#   - rsID update files and rsID-renamed chromosome-specific PLINK prefixes
# Example:
#   sbatch 3_mesc_indiv/1_prepare_inputs/run_1_4_prepare_study_rsid_genotype_for_mesc_indiv.sh

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/eqtl"
CHR="${SLURM_ARRAY_TASK_ID:?Need SLURM_ARRAY_TASK_ID}"

bash "${ROOT_CODE_DIR}/3_mesc_indiv/1_prepare_inputs/1_4_prepare_study_rsid_genotype_for_mesc_indiv.sh" "${CHR}"
