#!/usr/bin/env bash
#SBATCH --account=your-account
#SBATCH --job-name=sc_caqtl_h2med_ldsc
#SBATCH --partition=your-partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=50G
#SBATCH --time=12:00:00
#SBATCH --array=1-52%20
#SBATCH --output=3_mesc_indiv/logs/4_h2med_ldsc_munged/2_run_singlecell_caqtl_ldsc_munged_h2med_from_manifest_array_%A_%a.out
#SBATCH --error=3_mesc_indiv/logs/4_h2med_ldsc_munged/2_run_singlecell_caqtl_ldsc_munged_h2med_from_manifest_array_%A_%a.err

# Purpose: submit one LDSC-munged single-cell caQTL MESC h2med task per Slurm
# array index.
# Input:
#   - array index: h2med_run_id from the generated manifest
# Output:
#   - h2med outputs under 13_mesc/5_h2med_ldsc_munged/
# Example:
#   sbatch 3_mesc_indiv/4_h2med_ldsc_munged/2_run_singlecell_caqtl_ldsc_munged_h2med_from_manifest_array.sh

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

H2MED_RUN_ID="${SLURM_ARRAY_TASK_ID:?Need SLURM_ARRAY_TASK_ID}"
ROOT_CODE_DIR="${MESC_CODE_DIR}/caqtl"

bash "${ROOT_CODE_DIR}/3_mesc_indiv/4_h2med_ldsc_munged/2_run_singlecell_caqtl_ldsc_munged_h2med_from_manifest.sh" "${H2MED_RUN_ID}"
