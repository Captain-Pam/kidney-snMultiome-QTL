#!/usr/bin/env bash
# Purpose: create and apply chromosome-specific rsID update tables for the hg38 1000G EUR reference panel.
# Input:
#   - the first positional argument is one autosomal chromosome number (1-22) or ALL
#   - the optional second positional argument is FORCE to overwrite existing outputs
# Output:
#   - update tables under 1KGP/hg38/EUR_ref_rsid/1_update_tables
#   - rsID-renamed PLINK prefixes under 1KGP/hg38/EUR_ref_rsid
# Example:
#   bash 3_mesc_indiv/1_prepare_inputs/1_5_prepare_1kgp_eur_ref_hg38_rsid.sh 1
#   bash 3_mesc_indiv/1_prepare_inputs/1_5_prepare_1kgp_eur_ref_hg38_rsid.sh ALL

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/eqtl"
SOURCE_REF_DIR="${MESC_PANEL_DIR}/hg38/EUR_ref"
TARGET_REF_DIR="${MESC_PANEL_DIR}/hg38/EUR_ref_rsid"
TMP_ROOT="${MESC_TMP_DIR}/1kgp_eur_ref_hg38_rsid"
RSCRIPT="${MESC_RSCRIPT}"
TARGET="${1:-ALL}"
FORCE_MODE="${2:-}"

run_one_chr() {
  local chr="$1"
  local raw_prefix="${SOURCE_REF_DIR}/chr${chr}"
  local update_file="${TARGET_REF_DIR}/1_update_tables/chr${chr}.update_name.txt"
  local extract_file="${TARGET_REF_DIR}/1_update_tables/chr${chr}.extract_unique_source_ids.txt"
  local out_prefix="${TARGET_REF_DIR}/chr${chr}"
  local tmp_chr_dir="${TMP_ROOT}/chr${chr}"
  local tmp_prefix="${tmp_chr_dir}/chr${chr}.unique_source_ids"

  mkdir -p "${TARGET_REF_DIR}" "${TARGET_REF_DIR}/1_update_tables" "${tmp_chr_dir}"

  if [[ "${FORCE_MODE}" != "FORCE" && -f "${update_file}" && -f "${out_prefix}.bed" && -f "${out_prefix}.bim" && -f "${out_prefix}.fam" ]]; then
    echo "Chromosome ${chr} hg38 EUR rsID panel already exists; skipping"
    return 0
  fi

  "${RSCRIPT}" "${ROOT_CODE_DIR}/3_mesc_indiv/1_prepare_inputs/1_5_prepare_1kgp_eur_ref_hg38_rsid.R" --chr "${chr}"

  "${PLINK_BIN}" \
    --bfile "${raw_prefix}" \
    --extract "${extract_file}" \
    --make-bed \
    --allow-no-sex \
    --silent \
    --out "${tmp_prefix}"

  "${PLINK_BIN}" \
    --bfile "${tmp_prefix}" \
    --update-name "${update_file}" 2 1 \
    --make-bed \
    --allow-no-sex \
    --silent \
    --out "${out_prefix}"
}

if [[ "${TARGET}" == "ALL" ]]; then
  for chr in $(seq 1 22); do
    echo "Preparing hg38 EUR rsID reference for chromosome ${chr}"
    run_one_chr "${chr}"
  done
else
  if ! [[ "${TARGET}" =~ ^[0-9]+$ ]] || (( TARGET < 1 || TARGET > 22 )); then
    echo "Error: chromosome must be an integer from 1 to 22 or ALL" >&2
    exit 1
  fi
  echo "Preparing hg38 EUR rsID reference for chromosome ${TARGET}"
  run_one_chr "${TARGET}"
fi
