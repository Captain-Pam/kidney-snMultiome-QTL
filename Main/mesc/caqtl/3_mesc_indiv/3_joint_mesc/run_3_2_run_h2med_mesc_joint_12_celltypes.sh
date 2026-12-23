#!/usr/bin/env bash
#SBATCH --job-name=caqtl_joint_h2med
#SBATCH --account=your-account
#SBATCH --partition=your-partition
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=3_mesc_indiv/logs/3_joint_mesc/3_2_run_joint_h2med_%j.out
#SBATCH --error=3_mesc_indiv/logs/3_joint_mesc/3_2_run_joint_h2med_%j.err

# Purpose: submit one joint kidney_12celltypes caQTL MESC `--h2med` job for one prepared GWAS `.sumstats.gz`.
# Input:
#   - optional environment variable `GWAS_SUMSTATS`
# Output:
#   - one joint `all.h2med` and `categories.h2med` result
# Example:
#   sbatch 3_mesc_indiv/3_joint_mesc/run_3_2_run_h2med_mesc_joint_12_celltypes.sh

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/caqtl"
DEFAULT_GWAS_SUMSTATS="${MESC_LDSC_DIR}/sumstats/trait_one.sumstats.gz"
GWAS_SUMSTATS="${GWAS_SUMSTATS:-${DEFAULT_GWAS_SUMSTATS}}"

bash "${ROOT_CODE_DIR}/3_mesc_indiv/3_joint_mesc/3_2_run_h2med_mesc_joint_12_celltypes.sh" "${GWAS_SUMSTATS}"
