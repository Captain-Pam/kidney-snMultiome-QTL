#!/usr/bin/env bash
# Purpose: split the finalized expression-sample genotype PLINK files into per-chromosome PLINK prefixes
# so that the individual-level MESC workflow follows the official one-chromosome-at-a-time pattern.
# Input:
#   - the first positional argument is either one autosomal chromosome number (1-22) or ALL
# Output:
#   - ${MESC_EQTL_DIR}/13_mesc/3_expscore_indiv/1_genotype_by_chr/3_final_QCed.chr{chr}.bed/.bim/.fam
# Example:
#   bash 3_mesc_indiv/1_prepare_inputs/1_3_split_genotype_by_chr_for_mesc_indiv.sh 1
#   bash 3_mesc_indiv/1_prepare_inputs/1_3_split_genotype_by_chr_for_mesc_indiv.sh ALL

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

GENO_PREFIX="${MESC_GENOTYPE_DIR}/4_Final_3/plink/3_final_QCed"
OUT_DIR="${MESC_EQTL_DIR}/13_mesc/3_expscore_indiv/1_genotype_by_chr"
TARGET="${1:-ALL}"

run_one_chr() {
  local chr="$1"
  local out_prefix="${OUT_DIR}/3_final_QCed.chr${chr}"

  mkdir -p "${OUT_DIR}"

  "${PLINK_BIN}" \
    --bfile "${GENO_PREFIX}" \
    --chr "${chr}" \
    --make-bed \
    --allow-no-sex \
    --silent \
    --out "${out_prefix}"
}

if [[ "${TARGET}" == "ALL" ]]; then
  for chr in $(seq 1 22); do
    echo "Splitting genotype for chromosome ${chr}"
    run_one_chr "${chr}"
  done
else
  if ! [[ "${TARGET}" =~ ^[0-9]+$ ]] || (( TARGET < 1 || TARGET > 22 )); then
    echo "Error: chromosome must be an integer from 1 to 22 or ALL" >&2
    exit 1
  fi
  echo "Splitting genotype for chromosome ${TARGET}"
  run_one_chr "${TARGET}"
fi
