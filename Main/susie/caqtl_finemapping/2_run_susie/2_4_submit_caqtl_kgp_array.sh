#!/usr/bin/env bash
# Purpose:
# Submit the caQTL 1KGP hg38 LD SuSiE run as a Slurm chunk array.
#
# Input:
# 1. RESULT_ROOT/2_data/peak_chunks/chunk_manifest.tsv.
# 2. Slurm worker script 2_3_caqtl_kgp_array.sbatch.
#
# Output:
# 1. One Slurm array job ID.
# 2. Submission run markdown under RESULT_ROOT/9_doc.
#
# Example:
# bash 2_4_submit_caqtl_kgp_array.sh \
#   --result-root /path/to/data/caqtl_susie_1kgp_hg38 \
#   --array-concurrency 50

set -euo pipefail

usage() {
    cat <<'EOF'
Usage:
  bash 2_4_submit_caqtl_kgp_array.sh [options]

Options:
  --result-root DIR          Optional. Default: data/caqtl_susie_1kgp_hg38.
  --array-concurrency N      Optional. Default: 50.
  --threads N                Optional. Default: 2.
  --mem MEM                  Optional. Default: 24G.
  --time TIME                Optional. Default: 24:00:00.
  --min-susie-snps N         Optional. Default: 1.
  --outlier-thres N          Optional. Default: 5.
  --trim-intermediates MODE  Optional. true or false. Default: true.
  --keep-ld-rds MODE         Optional. true or false. Default: false.
  --plot-policy STR          Optional. cs_only, all, or none. Default: cs_only.
  --kgp-plink-prefix PREFIX  Optional. 1KGP hg38 EUR PLINK prefix.
  -h, --help                 Show this help message.
EOF
}

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
module_root="$(cd "${script_dir}/.." && pwd)"
result_root="${CAQTL_SUSIE_DIR:-data/caqtl_susie_1kgp_hg38}"
array_concurrency="50"
threads="2"
mem="24G"
time_limit="24:00:00"
min_susie_snps="1"
outlier_thres="5"
trim_intermediates="true"
keep_ld_rds="false"
plot_policy="cs_only"
kgp_plink_prefix="${KGP_PLINK_PREFIX:-data/reference/1kgp/hg38_eur}"
original_args=("$@")

while [[ $# -gt 0 ]]; do
    case "$1" in
        --result-root)
            result_root="$2"
            shift 2
            ;;
        --array-concurrency)
            array_concurrency="$2"
            shift 2
            ;;
        --threads)
            threads="$2"
            shift 2
            ;;
        --mem)
            mem="$2"
            shift 2
            ;;
        --time)
            time_limit="$2"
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
        --kgp-plink-prefix)
            kgp_plink_prefix="$2"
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

chunk_manifest="${result_root}/2_data/peak_chunks/chunk_manifest.tsv"
if [[ ! -s "${chunk_manifest}" ]]; then
    echo "Chunk manifest not found: ${chunk_manifest}" >&2
    exit 1
fi
n_chunks="$(awk 'NR>1{count++} END{print count+0}' "${chunk_manifest}")"
if [[ "${n_chunks}" -lt 1 ]]; then
    echo "No chunk rows found in ${chunk_manifest}" >&2
    exit 1
fi

mkdir -p "${result_root}/1_run_log/slurm" "${result_root}/9_doc"
run_doc="${result_root}/9_doc/3_caqtl_kgp_array_submit_run.md"
{
    echo "# caQTL 1KGP hg38 SuSiE Slurm Submit Run"
    echo
    echo "- Date: $(date '+%F %T')"
    echo "- Code directory: ${module_root}"
    echo "- Result root: ${result_root}"
    echo "- n_chunks: ${n_chunks}"
    echo "- array_concurrency: ${array_concurrency}"
    echo "- threads: ${threads}"
    echo "- mem: ${mem}"
    echo "- time: ${time_limit}"
    echo "- min_susie_snps: ${min_susie_snps}"
    echo "- outlier_thres: ${outlier_thres}"
    echo "- trim_intermediates: ${trim_intermediates}"
    echo "- keep_ld_rds: ${keep_ld_rds}"
    echo "- plot_policy: ${plot_policy}"
    echo "- 1KGP PLINK prefix: ${kgp_plink_prefix}"
    echo
    echo "Command:"
    printf '\n```bash\n'
    printf '%q ' "$0" "${original_args[@]}"
    printf '\n```\n'
} > "${run_doc}"

# Site settings, passed on the command line because an #SBATCH directive cannot
# expand a shell variable. Each is omitted when its variable is unset.
site_opts=()
[ -n "${SLURM_ACCOUNT:-}" ] && site_opts+=(--account="${SLURM_ACCOUNT}")
[ -n "${SLURM_CPU_PARTITION:-}" ] && site_opts+=(--partition="${SLURM_CPU_PARTITION}")

job_id="$(
    sbatch --parsable \
        ${site_opts[@]+"${site_opts[@]}"} \
        --array="1-${n_chunks}%${array_concurrency}" \
        --cpus-per-task="${threads}" \
        --mem="${mem}" \
        --time="${time_limit}" \
        --output="${result_root}/1_run_log/slurm/%x_%A_%a.out" \
        --error="${result_root}/1_run_log/slurm/%x_%A_%a.err" \
        --export=ALL,RESULT_ROOT="${result_root}",SCRIPT_DIR="${script_dir}",THREADS="${threads}",MIN_SUSIE_SNPS="${min_susie_snps}",OUTLIER_THRES="${outlier_thres}",TRIM_INTERMEDIATES="${trim_intermediates}",KEEP_LD_RDS="${keep_ld_rds}",PLOT_POLICY="${plot_policy}",KGP_PLINK_PREFIX="${kgp_plink_prefix}" \
        "${script_dir}/2_3_caqtl_kgp_array.sbatch"
)"

echo "- Slurm job ID: ${job_id}" >> "${run_doc}"
echo "[submitted] ${job_id}"
echo "[doc] ${run_doc}"
