#!/usr/bin/env bash
# Purpose:
# Run one chunk of caQTL 1KGP hg38 LD SuSiE cases. Each case builds a PLINK
# subset/raw genotype file, runs SuSiE, and optionally trims large PLINK
# intermediates.
#
# Input:
# 1. RESULT_ROOT/2_data/peak_chunks/chunk_manifest.tsv.
# 2. Per-case input files under RESULT_ROOT/2_data/cases.
#
# Output:
# 1. Per-case SuSiE outputs under RESULT_ROOT/3_outputs.
# 2. Per-case summaries under RESULT_ROOT/4_summary/case_summaries.
#
# Example:
# bash 2_2_run_one_caqtl_kgp_chunk.sh \
#   --result-root /path/to/data/caqtl_susie_1kgp_hg38 \
#   --task-id 1

set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash 2_2_run_one_caqtl_kgp_chunk.sh --task-id N [options]

Options:
  --result-root DIR          Optional. Default: data/caqtl_susie_1kgp_hg38.
  --chunk-manifest FILE      Optional. Default: RESULT_ROOT/2_data/peak_chunks/chunk_manifest.tsv.
  --task-id N                Required. 1-based chunk manifest row.
  --kgp-plink-prefix PREFIX  Optional. 1KGP hg38 EUR PLINK prefix.
  --plink-bin BIN            Optional. PLINK v1.9 binary.
  --threads N                Optional. Default: 2.
  --min-susie-snps N         Optional. Default: 1.
  --outlier-thres N          Optional. Default: 5.
  --trim-intermediates MODE  Optional. true or false. Default: true.
  --keep-ld-rds MODE         Optional. true or false. Default: false.
  --plot-policy STR          Optional. cs_only, all, or none. Default: cs_only.
  --rscript-bin BIN          Optional. Default: Rscript, or $RSCRIPT_BIN.
  -h, --help                 Show this help message.
EOF
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
module_root="$(cd "${script_dir}/.." && pwd)"
result_root="${CAQTL_SUSIE_DIR:-data/caqtl_susie_1kgp_hg38}"
chunk_manifest=""
task_id=""
kgp_plink_prefix="${KGP_PLINK_PREFIX:-data/reference/1kgp/hg38_eur}"
plink_bin="${PLINK_BIN:-plink}"
rscript_bin="${RSCRIPT_BIN:-Rscript}"
threads="2"
min_susie_snps="1"
outlier_thres="5"
trim_intermediates="true"
keep_ld_rds="false"
plot_policy="cs_only"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --result-root)
            result_root="$2"
            shift 2
            ;;
        --chunk-manifest)
            chunk_manifest="$2"
            shift 2
            ;;
        --task-id)
            task_id="$2"
            shift 2
            ;;
        --kgp-plink-prefix)
            kgp_plink_prefix="$2"
            shift 2
            ;;
        --plink-bin)
            plink_bin="$2"
            shift 2
            ;;
        --threads)
            threads="$2"
            shift 2
            ;;
        --min-susie-snps)
            min_susie_snps="$2"
            shift 2
            ;;
        --outlier-thres)
            outlier_thres="$2"
            shift 2
            ;;
        --trim-intermediates)
            trim_intermediates="$2"
            shift 2
            ;;
        --keep-ld-rds)
            keep_ld_rds="$2"
            shift 2
            ;;
        --plot-policy)
            plot_policy="$2"
            shift 2
            ;;
        --rscript-bin)
            rscript_bin="$2"
            shift 2
            ;;
        -h|--help)
            usage
            exit 0
            ;;
        *)
            echo "Unknown argument: $1" >&2
            usage >&2
            exit 1
            ;;
    esac
done

if [[ -z "${task_id}" ]]; then
    echo "--task-id is required." >&2
    usage >&2
    exit 1
fi
if [[ -z "${chunk_manifest}" ]]; then
    chunk_manifest="${result_root}/2_data/peak_chunks/chunk_manifest.tsv"
fi
if [[ "${trim_intermediates}" != "true" && "${trim_intermediates}" != "false" ]]; then
    echo "--trim-intermediates must be true or false." >&2
    exit 1
fi

prepared_cases="${result_root}/2_data/prepared_cases.tsv"
if [[ ! -s "${chunk_manifest}" || ! -s "${prepared_cases}" ]]; then
    echo "Required manifest or prepared case file is missing." >&2
    exit 1
fi

chunk_row="$(awk -v task_id="${task_id}" 'BEGIN{FS=OFS="\t"} NR==1{for(i=1;i<=NF;i++){h[$i]=i}; next} NR==task_id+1{print $h["chunk_label"], $h["case_file"], $h["n_cases"]}' "${chunk_manifest}")"
if [[ -z "${chunk_row}" ]]; then
    echo "No chunk row found for task-id ${task_id}" >&2
    exit 1
fi
chunk_label="$(printf '%s' "${chunk_row}" | awk -F'\t' '{print $1}')"
case_file="$(printf '%s' "${chunk_row}" | awk -F'\t' '{print $2}')"
n_cases="$(printf '%s' "${chunk_row}" | awk -F'\t' '{print $3}')"
if [[ ! -s "${case_file}" ]]; then
    echo "Case file missing or empty: ${case_file}" >&2
    exit 1
fi

echo "[chunk] ${chunk_label} cases=${n_cases}"

get_case_dir() {
    local case_id="$1"
    awk -v case_id="${case_id}" 'BEGIN{FS="\t"} NR==1{for(i=1;i<=NF;i++){h[$i]=i}; next} $h["case_id"]==case_id{print $h["case_dir"]; exit}' "${prepared_cases}"
}

while IFS=$'\t' read -r case_id; do
    [[ -z "${case_id}" ]] && continue
    case_dir="$(get_case_dir "${case_id}")"
    if [[ -z "${case_dir}" ]]; then
        echo "[skip missing case_dir] ${case_id}" >&2
        continue
    fi
    extract_file="${case_dir}/variants.extract.txt"
    a1_file="${case_dir}/a1_alleles.tsv"
    keep_file="${case_dir}/samples.keep"
    subset_prefix="${case_dir}/case_subset"
    raw_prefix="${case_dir}/case_genotypes"

    for required_file in "${extract_file}" "${a1_file}" "${keep_file}" "${kgp_plink_prefix}.bed" "${kgp_plink_prefix}.bim" "${kgp_plink_prefix}.fam"; do
        if [[ ! -s "${required_file}" ]]; then
            echo "Required file missing or empty for ${case_id}: ${required_file}" >&2
            exit 1
        fi
    done

    echo "[plink subset] ${case_id}"
    "${plink_bin}" \
        --bfile "${kgp_plink_prefix}" \
        --keep "${keep_file}" \
        --extract "${extract_file}" \
        --keep-allele-order \
        --a1-allele "${a1_file}" 2 1 \
        --make-bed \
        --threads "${threads}" \
        --out "${subset_prefix}"

    echo "[plink raw] ${case_id}"
    "${plink_bin}" \
        --bfile "${subset_prefix}" \
        --keep-allele-order \
        --recode A \
        --threads "${threads}" \
        --out "${raw_prefix}"

    echo "[susie] ${case_id}"
    "${rscript_bin}" "${script_dir}/2_1_run_one_caqtl_kgp_peak.R" \
        --result-root "${result_root}" \
        --case-id "${case_id}" \
        --min-susie-snps "${min_susie_snps}" \
        --outlier-thres "${outlier_thres}" \
        --keep-ld-rds "${keep_ld_rds}" \
        --plot-policy "${plot_policy}"

    if [[ "${trim_intermediates}" == "true" ]]; then
        echo "[trim intermediates] ${case_id}"
        find "${case_dir}" -maxdepth 1 -type f \( \
            -name 'case_subset.*' -o \
            -name 'case_genotypes.*' \
        \) -delete
    fi
done < "${case_file}"

echo "[chunk done] ${chunk_label}"
