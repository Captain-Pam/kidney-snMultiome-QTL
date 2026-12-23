#!/usr/bin/env bash
#SBATCH --account=your-account
#SBATCH --job-name=sc_caqtl_h2med_collect
#SBATCH --partition=your-partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=01:00:00
#SBATCH --output=3_mesc_indiv/logs/4_h2med_ldsc_munged/3_collect_singlecell_caqtl_ldsc_munged_h2med_summary_%j.out
#SBATCH --error=3_mesc_indiv/logs/4_h2med_ldsc_munged/3_collect_singlecell_caqtl_ldsc_munged_h2med_summary_%j.err

# Purpose: submit collection of LDSC-munged single-cell caQTL MESC h2med
# results.
# Input:
#   - manifest and h2med outputs from steps 1 and 2
# Output:
#   - summary TSVs under 13_mesc/5_h2med_ldsc_munged/3_summaries/
# Example:
#   sbatch 3_mesc_indiv/4_h2med_ldsc_munged/3_collect_singlecell_caqtl_ldsc_munged_h2med_summary.sh

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/caqtl"
R_BIN="${MESC_RSCRIPT}"

"${R_BIN}" "${ROOT_CODE_DIR}/3_mesc_indiv/4_h2med_ldsc_munged/3_collect_singlecell_caqtl_ldsc_munged_h2med_summary.R"
