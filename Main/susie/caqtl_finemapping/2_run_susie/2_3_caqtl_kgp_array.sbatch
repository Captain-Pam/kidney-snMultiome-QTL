#!/usr/bin/env bash
# Purpose:
# Slurm array worker for the caQTL 1KGP hg38 LD SuSiE chunk workflow. The
# submit wrapper exports RESULT_ROOT, SCRIPT_DIR, and runtime parameters.
#
# Input:
# 1. RESULT_ROOT/2_data/peak_chunks/chunk_manifest.tsv.
# 2. Per-case prepared inputs under RESULT_ROOT/2_data/cases.
#
# Output:
# 1. Per-case SuSiE outputs and summary files.
#
# Example:
# sbatch --array=1-10%5 --export=ALL,RESULT_ROOT=/path/to/result 2_3_caqtl_kgp_array.sbatch

#SBATCH --job-name=caqtl_kgp_hg38
#SBATCH --cpus-per-task=2
#SBATCH --mem=24G
#SBATCH --time=24:00:00

set -euo pipefail

if [[ -z "${RESULT_ROOT:-}" ]]; then
    echo "RESULT_ROOT environment variable is required." >&2
    exit 1
fi

SCRIPT_DIR="${SCRIPT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
THREADS="${THREADS:-2}"
MIN_SUSIE_SNPS="${MIN_SUSIE_SNPS:-1}"
OUTLIER_THRES="${OUTLIER_THRES:-5}"
TRIM_INTERMEDIATES="${TRIM_INTERMEDIATES:-true}"
KEEP_LD_RDS="${KEEP_LD_RDS:-false}"
PLOT_POLICY="${PLOT_POLICY:-cs_only}"
KGP_PLINK_PREFIX="${KGP_PLINK_PREFIX:-data/reference/1kgp/hg38_eur}"

echo "[array task] ${SLURM_ARRAY_TASK_ID}"
bash "${SCRIPT_DIR}/2_2_run_one_caqtl_kgp_chunk.sh" \
    --result-root "${RESULT_ROOT}" \
    --task-id "${SLURM_ARRAY_TASK_ID}" \
    --kgp-plink-prefix "${KGP_PLINK_PREFIX}" \
    --threads "${THREADS}" \
    --min-susie-snps "${MIN_SUSIE_SNPS}" \
    --outlier-thres "${OUTLIER_THRES}" \
    --trim-intermediates "${TRIM_INTERMEDIATES}" \
    --keep-ld-rds "${KEEP_LD_RDS}" \
    --plot-policy "${PLOT_POLICY}"
