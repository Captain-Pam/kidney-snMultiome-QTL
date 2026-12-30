#!/usr/bin/env bash
# Purpose:
# Run the caQTL 1KGP hg38 res_susie.csv merge step and write run/result
# markdown records under the result root.
#
# Input:
# 1. RESULT_ROOT/3_outputs/<celltype>/<peak>/res_susie.csv
#
# Output:
# 1. RESULT_ROOT/4_summary/caqtl_kgp_hg38_res_susie_merged_all_celltypes.tsv.gz
# 2. RESULT_ROOT/4_summary/caqtl_kgp_hg38_res_susie_merged_by_celltype.tsv
# 3. RESULT_ROOT/4_summary/caqtl_kgp_hg38_res_susie_merged_source_files.tsv
# 4. RESULT_ROOT/9_doc/6_merge_caqtl_res_susie_run.md
# 5. RESULT_ROOT/9_doc/7_merge_caqtl_res_susie_result.md
#
# Example:
# bash 4_run_merge_caqtl_res_susie_all_celltypes.sh

set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
module_root="$(cd "${script_dir}/.." && pwd)"
result_root="${CAQTL_SUSIE_DIR:-data/caqtl_susie_1kgp_hg38}"
rscript_bin="${RSCRIPT_BIN:-Rscript}"

mkdir -p "${result_root}/1_run_log" "${result_root}/9_doc"
timestamp="$(date +%Y%m%d_%H%M%S)"
main_log="${result_root}/1_run_log/merge_caqtl_res_susie_${timestamp}.log"
run_doc="${result_root}/9_doc/6_merge_caqtl_res_susie_run.md"
result_doc="${result_root}/9_doc/7_merge_caqtl_res_susie_result.md"

{
    echo "# caQTL 1KGP hg38 res_susie Merge Run"
    echo
    echo "- Date: $(date '+%F %T')"
    echo "- Code directory: ${script_dir}"
    echo "- Result root: ${result_root}"
    echo "- Rscript binary: ${rscript_bin}"
    echo
    echo "Command:"
    printf '\n```bash\n'
    printf 'bash %q\n' "$0"
    printf '```\n'
} > "${run_doc}"

{
    echo "[start] $(date '+%F %T')"
    echo "[step 1] Merge all caQTL 1KGP res_susie.csv files"
    "${rscript_bin}" "${script_dir}/4_1_merge_caqtl_res_susie_all_celltypes.R"
    echo "[finish] $(date '+%F %T')"
} 2>&1 | tee "${main_log}"

merged_file="${result_root}/4_summary/caqtl_kgp_hg38_res_susie_merged_all_celltypes.tsv.gz"
source_file="${result_root}/4_summary/caqtl_kgp_hg38_res_susie_merged_source_files.tsv"
by_celltype_file="${result_root}/4_summary/caqtl_kgp_hg38_res_susie_merged_by_celltype.tsv"
total_files="$(awk -F'\t' 'NR > 1 {n += 1} END {print n + 0}' "${source_file}")"
total_rows="$(awk -F'\t' 'NR > 1 {s += $5} END {print s + 0}' "${source_file}")"

{
    echo "# caQTL 1KGP hg38 res_susie Merge Result"
    echo
    echo "- Date: $(date '+%F %T')"
    echo "- Result root: ${result_root}"
    echo "- Main log: ${main_log}"
    echo "- Merged table: ${merged_file}"
    echo "- By-celltype summary: ${by_celltype_file}"
    echo "- Source files summary: ${source_file}"
    echo "- Source files merged: ${total_files}"
    echo "- Total merged rows: ${total_rows}"
    echo
    echo "## By-celltype Rows"
    echo
    printf '```text\n'
    cat "${by_celltype_file}"
    printf '\n```\n'
} > "${result_doc}"

echo "[doc] ${run_doc}"
echo "[doc] ${result_doc}"
