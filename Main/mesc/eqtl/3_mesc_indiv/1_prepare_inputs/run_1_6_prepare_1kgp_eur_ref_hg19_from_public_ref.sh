#!/usr/bin/env bash
#SBATCH --job-name=mesc_1kgp_hg19
#SBATCH --account=your-account
#SBATCH --partition=your-partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=24G
#SBATCH --time=12:00:00
#SBATCH --array=1-22
#SBATCH --output=3_mesc_indiv/logs/1_prepare_inputs/1_6_prepare_1kgp_hg19_%A_%a.out
#SBATCH --error=3_mesc_indiv/logs/1_prepare_inputs/1_6_prepare_1kgp_hg19_%A_%a.err

# Purpose: submit target-chromosome-specific hg19 1KGP EUR panel preparation jobs.
# Input:
#   - SLURM array task id 1-22
# Output:
#   - hg19 1KGP EUR PLINK prefixes under 1KGP/hg19/EUR_ref_rsid_hg19
# Example:
#   sbatch 3_mesc_indiv/1_prepare_inputs/run_1_6_prepare_1kgp_eur_ref_hg19_from_public_ref.sh

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/eqtl"
CHR="${SLURM_ARRAY_TASK_ID:?Need SLURM_ARRAY_TASK_ID}"
FORCE_MODE="${FORCE_MODE:-}"

bash "${ROOT_CODE_DIR}/3_mesc_indiv/1_prepare_inputs/1_6_prepare_1kgp_eur_ref_hg19_from_public_ref.sh" "${CHR}" "${FORCE_MODE}"
