#!/usr/bin/env bash
# Purpose: create the hg19 1000G EUR reference panel for one target chromosome by starting from
# the hg38 rsID-renamed EUR panel and replacing chromosome and base-pair coordinates with hg19
# values recovered from the corrected public reference by rsID.
# Input:
#   - the first positional argument is one autosomal target chromosome number (1-22) or ALL
#   - the optional second positional argument is FORCE to overwrite existing outputs
# Output:
#   - transfer tables under 1KGP/hg19/EUR_ref_rsid_hg19/1_transfer_tables/chr{N}
#   - final hg19 PLINK prefixes under 1KGP/hg19/EUR_ref_rsid_hg19/chr{N}
# Example:
#   bash 3_mesc_indiv/1_prepare_inputs/1_6_prepare_1kgp_eur_ref_hg19_from_public_ref.sh 1
#   bash 3_mesc_indiv/1_prepare_inputs/1_6_prepare_1kgp_eur_ref_hg19_from_public_ref.sh ALL

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

ROOT_CODE_DIR="${MESC_CODE_DIR}/eqtl"
SOURCE_REF_DIR="${MESC_PANEL_DIR}/hg38/EUR_ref_rsid"
TARGET_REF_DIR="${MESC_PANEL_DIR}/hg19/EUR_ref_rsid_hg19"
TMP_ROOT="${MESC_TMP_DIR}/1kgp_eur_ref_hg19_transfer"
RSCRIPT="${MESC_RSCRIPT}"
TARGET="${1:-ALL}"
FORCE_MODE="${2:-}"

run_one_chr() {
  local chr="$1"
  local transfer_chr_dir="${TARGET_REF_DIR}/1_transfer_tables/chr${chr}"
  local manifest_file="${transfer_chr_dir}/piece_manifest.tsv"
  local out_prefix="${TARGET_REF_DIR}/chr${chr}"
  local tmp_chr_dir="${TMP_ROOT}/chr${chr}"

  mkdir -p "${TARGET_REF_DIR}" "${transfer_chr_dir}" "${tmp_chr_dir}"

  if [[ "${FORCE_MODE}" != "FORCE" && -f "${out_prefix}.bed" && -f "${out_prefix}.bim" && -f "${out_prefix}.fam" ]]; then
    echo "Target hg19 chromosome ${chr} reference already exists; skipping"
    return 0
  fi

  "${RSCRIPT}" "${ROOT_CODE_DIR}/3_mesc_indiv/1_prepare_inputs/1_6_prepare_1kgp_eur_ref_hg19_from_public_ref.R" --chr "${chr}"

  if [[ ! -s "${manifest_file}" ]]; then
    echo "No transfer manifest rows were generated for target chromosome ${chr}" >&2
    return 1
  fi

  local -a piece_prefixes=()
  while IFS=$'\t' read -r target_chr source_chr source_prefix piece_prefix extract_file update_map_file update_chr_file transfer_rows; do
    if [[ "${target_chr}" == "target_chr" ]]; then
      continue
    fi

    local subset_prefix="${tmp_chr_dir}/source_chr${source_chr}.subset"
    local -a cmd=(
      "${PLINK_BIN}"
      --bfile "${source_prefix}"
      --extract "${extract_file}"
      --make-bed
      --allow-no-sex
      --silent
      --out "${subset_prefix}"
    )

    "${cmd[@]}"

    local -a rewrite_cmd=(
      "${PLINK_BIN}"
      --bfile "${subset_prefix}"
      --update-map "${update_map_file}" 2 1
      --update-chr "${update_chr_file}" 2 1
      --make-bed
      --allow-no-sex
      --silent
      --out "${piece_prefix}"
    )

    "${rewrite_cmd[@]}"

    piece_prefixes+=("${piece_prefix}")
  done < "${manifest_file}"

  if (( ${#piece_prefixes[@]} == 0 )); then
    echo "No transferable pieces were produced for target chromosome ${chr}" >&2
    return 1
  fi

  if (( ${#piece_prefixes[@]} == 1 )); then
    cp "${piece_prefixes[0]}.bed" "${out_prefix}.bed"
    cp "${piece_prefixes[0]}.bim" "${out_prefix}.bim"
    cp "${piece_prefixes[0]}.fam" "${out_prefix}.fam"
  else
    local merge_list="${transfer_chr_dir}/chr${chr}.merge_list.txt"
    : > "${merge_list}"
    for ((i = 1; i < ${#piece_prefixes[@]}; i++)); do
      echo "${piece_prefixes[i]}" >> "${merge_list}"
    done

    "${PLINK_BIN}" \
      --bfile "${piece_prefixes[0]}" \
      --merge-list "${merge_list}" \
      --make-bed \
      --allow-no-sex \
      --silent \
      --out "${out_prefix}"
  fi
}

if [[ "${TARGET}" == "ALL" ]]; then
  for chr in $(seq 1 22); do
    echo "Preparing hg19 EUR reference for target chromosome ${chr}"
    run_one_chr "${chr}"
  done
else
  if ! [[ "${TARGET}" =~ ^[0-9]+$ ]] || (( TARGET < 1 || TARGET > 22 )); then
    echo "Error: chromosome must be an integer from 1 to 22 or ALL" >&2
    exit 1
  fi
  echo "Preparing hg19 EUR reference for target chromosome ${TARGET}"
  run_one_chr "${TARGET}"
fi
