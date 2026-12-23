#!/usr/bin/env bash
# Purpose: create a chromosome-specific rsID update table and apply it to the split genotype PLINK files.
# Input:
#   - the first positional argument is one autosomal chromosome number (1-22) or ALL
#   - the optional second positional argument is FORCE to overwrite existing outputs
# Output:
#   - update tables under 13_mesc/3_expscore_indiv/2_rsid_update_by_chr
#   - rsID-renamed PLINK prefixes under 13_mesc/3_expscore_indiv/3_genotype_rsid_by_chr
# Example:
#   bash 3_mesc_indiv/1_prepare_inputs/1_4_prepare_study_rsid_genotype_for_mesc_indiv.sh 1
#   bash 3_mesc_indiv/1_prepare_inputs/1_4_prepare_study_rsid_genotype_for_mesc_indiv.sh ALL

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/eqtl"
RESULT_ROOT="${MESC_EQTL_DIR}/13_mesc"
RSCRIPT="${MESC_RSCRIPT}"
TARGET="${1:-ALL}"
FORCE_MODE="${2:-}"

run_one_chr() {
  local chr="$1"
  local raw_prefix="${RESULT_ROOT}/3_expscore_indiv/1_genotype_by_chr/3_final_QCed.chr${chr}"
  local update_file="${RESULT_ROOT}/3_expscore_indiv/2_rsid_update_by_chr/chr${chr}.update_name.txt"
  local out_prefix="${RESULT_ROOT}/3_expscore_indiv/3_genotype_rsid_by_chr/3_final_QCed.rsid.chr${chr}"

  if [[ "${FORCE_MODE}" != "FORCE" && -f "${update_file}" && -f "${out_prefix}.bed" && -f "${out_prefix}.bim" && -f "${out_prefix}.fam" ]]; then
    echo "Chromosome ${chr} rsID-renamed genotype already exists; skipping"
    return 0
  fi

  "${RSCRIPT}" "${ROOT_CODE_DIR}/3_mesc_indiv/1_prepare_inputs/1_4_prepare_study_rsid_genotype_for_mesc_indiv.R" --chr "${chr}"

  "${PLINK_BIN}" \
    --bfile "${raw_prefix}" \
    --update-name "${update_file}" 2 1 \
    --make-bed \
    --allow-no-sex \
    --silent \
    --out "${out_prefix}"
}

if [[ "${TARGET}" == "ALL" ]]; then
  for chr in $(seq 1 22); do
    echo "Preparing rsID-renamed genotype for chromosome ${chr}"
    run_one_chr "${chr}"
  done
else
  if ! [[ "${TARGET}" =~ ^[0-9]+$ ]] || (( TARGET < 1 || TARGET > 22 )); then
    echo "Error: chromosome must be an integer from 1 to 22 or ALL" >&2
    exit 1
  fi
  echo "Preparing rsID-renamed genotype for chromosome ${TARGET}"
  run_one_chr "${TARGET}"
fi
