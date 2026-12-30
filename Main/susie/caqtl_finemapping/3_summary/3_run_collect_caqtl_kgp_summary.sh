#!/usr/bin/env bash
# Purpose:
# Run the caQTL 1KGP hg38 LD SuSiE summary collection step.
#
# Input:
# 1. RESULT_ROOT/2_data/prepared_cases.tsv.
# 2. RESULT_ROOT/4_summary/case_summaries/*.tsv.
#
# Output:
# 1. Final summary tables under RESULT_ROOT/4_summary.
# 2. Result markdown under RESULT_ROOT/9_doc.
#
# Example:
# bash 3_run_collect_caqtl_kgp_summary.sh \
#   --result-root /path/to/data/caqtl_susie_1kgp_hg38

set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash 3_run_collect_caqtl_kgp_summary.sh [options]

Options:
  --result-root DIR  Optional. Default: data/caqtl_susie_1kgp_hg38.
  --rscript-bin BIN  Optional. Default: Rscript, or $RSCRIPT_BIN.
  -h, --help         Show this help message.
EOF
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
module_root="$(cd "${script_dir}/.." && pwd)"
result_root="${CAQTL_SUSIE_DIR:-data/caqtl_susie_1kgp_hg38}"
rscript_bin="${RSCRIPT_BIN:-Rscript}"
original_args=("$@")

while [[ $# -gt 0 ]]; do
    case "$1" in
        --result-root)
            result_root="$2"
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

mkdir -p "${result_root}/9_doc"
run_doc="${result_root}/9_doc/4_caqtl_kgp_collect_run.md"
{
    echo "# caQTL 1KGP hg38 SuSiE Summary Collect Run"
    echo
    echo "- Date: $(date '+%F %T')"
    echo "- Code directory: ${module_root}"
    echo "- Result root: ${result_root}"
    echo
    echo "Command:"
    printf '\n```bash\n'
    printf '%q ' "$0" "${original_args[@]}"
    printf '\n```\n'
} > "${run_doc}"

echo "[collect] ${result_root}"
"${rscript_bin}" "${script_dir}/3_1_collect_caqtl_kgp_summary.R" \
    --result-root "${result_root}"
echo "[doc] ${run_doc}"
