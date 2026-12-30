#!/usr/bin/env bash
# Purpose:
# Run the manifest and input preparation steps for the caQTL 1KGP hg38 LD
# SuSiE workflow.
#
# Input:
# 1. caQTL RASQUAL FDR0.1 tables, one per cell type.
# 2. 1KGP hg38 EUR PLINK reference.
#
# Output:
# 1. RESULT_ROOT/2_data/full_cases.tsv.
# 2. RESULT_ROOT/2_data/prepared_cases.tsv and peak chunk files.
# 3. Run documentation under RESULT_ROOT/9_doc.
#
# Example:
# bash 1_run_prepare_caqtl_kgp_full.sh \
#   --result-root /path/to/data/caqtl_susie_1kgp_hg38 \
#   --max-cases 5

set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash 1_run_prepare_caqtl_kgp_full.sh [options]

Options:
  --result-root DIR          Optional. Default: data/caqtl_susie_1kgp_hg38.
  --celltypes STR            Optional. Comma-separated cell types.
  --max-cases N              Optional. Limit case count for smoke tests.
  --kgp-plink-prefix PREFIX  Optional. 1KGP hg38 EUR PLINK prefix.
  --palindromic-policy STR   Optional. keep or drop. Default: keep.
  --min-snps N               Optional. Default: 1.
  --chunk-size N             Optional. Default: 100.
  --rscript-bin BIN          Optional. Default: Rscript, or $RSCRIPT_BIN.
  -h, --help                 Show this help message.
EOF
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
module_root="$(cd "${script_dir}/.." && pwd)"
result_root="${CAQTL_SUSIE_DIR:-data/caqtl_susie_1kgp_hg38}"
celltypes=""
max_cases=""
kgp_plink_prefix="${KGP_PLINK_PREFIX:-data/reference/1kgp/hg38_eur}"
palindromic_policy="keep"
min_snps="1"
chunk_size="100"
rscript_bin="${RSCRIPT_BIN:-Rscript}"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --result-root)
            result_root="$2"
            shift 2
            ;;
        --celltypes)
            celltypes="$2"
            shift 2
            ;;
        --max-cases)
            max_cases="$2"
            shift 2
            ;;
        --kgp-plink-prefix)
            kgp_plink_prefix="$2"
            shift 2
            ;;
        --palindromic-policy)
            palindromic_policy="$2"
            shift 2
            ;;
        --min-snps)
            min_snps="$2"
            shift 2
            ;;
        --chunk-size)
            chunk_size="$2"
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

mkdir -p "${result_root}/9_doc" "${result_root}/1_run_log"

manifest_cmd=(
    "${rscript_bin}" "${script_dir}/1_1_make_caqtl_kgp_manifest.R"
    --result-root "${result_root}"
)
if [[ -n "${celltypes}" ]]; then
    manifest_cmd+=(--celltypes "${celltypes}")
fi
if [[ -n "${max_cases}" ]]; then
    manifest_cmd+=(--max-cases "${max_cases}")
fi

prepare_cmd=(
    "${rscript_bin}" "${script_dir}/1_2_prepare_caqtl_kgp_inputs.R"
    --result-root "${result_root}"
    --kgp-plink-prefix "${kgp_plink_prefix}"
    --palindromic-policy "${palindromic_policy}"
    --min-snps "${min_snps}"
    --chunk-size "${chunk_size}"
)

run_doc="${result_root}/9_doc/0_caqtl_kgp_full_run_plan.md"
{
    echo "# caQTL 1KGP hg38 Full SuSiE Run Plan"
    echo
    echo "## Parameters"
    echo
    echo "- Date: $(date '+%F %T')"
    echo "- Code directory: ${module_root}"
    echo "- Result root: ${result_root}"
    echo "- 1KGP PLINK prefix: ${kgp_plink_prefix}"
    echo "- palindromic_policy: ${palindromic_policy}"
    echo "- min_snps: ${min_snps}"
    echo "- chunk_size: ${chunk_size}"
    echo "- max_cases: ${max_cases:-NA}"
    echo
    echo "## Commands"
    echo
    printf '```bash\n'
    printf '%q ' "${manifest_cmd[@]}"
    printf '\n'
    printf '%q ' "${prepare_cmd[@]}"
    printf '\n```\n'
} > "${run_doc}"

echo "[step 1] Build manifest"
"${manifest_cmd[@]}"

echo "[step 2] Prepare PLINK and SuSiE inputs"
"${prepare_cmd[@]}"

echo "[doc] ${run_doc}"
