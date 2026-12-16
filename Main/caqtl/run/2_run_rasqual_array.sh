#!/usr/bin/env bash
# Purpose: Run one cell-type/chromosome/mode RASQUAL task from a task table.
# Inputs:  TASKS_FILE, SLURM_ARRAY_TASK_ID, TASK_OFFSET and ordered RASQUAL inputs.
# Outputs: OUTPUT_ROOT/<cell_type>/<run_label>/rasqual_*.txt.
# Run:     bash run/1_make_tasks.sh   # prints the sbatch commands to use
#
# Job-array size limit. A cluster will not accept an array whose largest index
# reaches its MaxArraySize (Slurm's built-in default is 1001, i.e. indices
# 0-1000); `sbatch --array=0-1055` is then refused outright with
#
#   sbatch: error: Batch job submission failed: Invalid job array specification
#
# The 1,056 final tasks exceed that default, and raising the range does not
# help: MaxArraySize caps the index, so --array=1000-1055 is refused as well.
# The global task index is therefore SLURM_ARRAY_TASK_ID + TASK_OFFSET, and
# each batch is submitted as --array=0-<size-1> with its first task as the
# offset. run/1_make_tasks.sh reads the limit from Slurm and prints the
# submissions; where the table fits in one array it prints a single command and
# TASK_OFFSET stays 0.
#
# The partition is not set here because partition names are site-specific; the
# submit commands printed by 1_make_tasks.sh pass it from the repository config
# (see config.example.sh).

#SBATCH --job-name=caqtl_rasqual
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=3-00:00:00
#SBATCH --output=run/rasqual_%A_%a.out
#SBATCH --error=run/rasqual_%A_%a.err

set -euo pipefail

RASQUAL_BIN="${RASQUAL_BIN:-software/rasqual/bin/rasqual}"
RASQUAL_ROOT="prepare_data/output/rasqual"
TASKS_FILE="${TASKS_FILE:-run/final_tasks.tsv}"
OUTPUT_ROOT="${OUTPUT_ROOT:-run/output}"
array_id="${SLURM_ARRAY_TASK_ID:?Submit this script as a Slurm array}"
task_id=$((array_id + ${TASK_OFFSET:-0}))

record="$(awk -F '\t' -v line="$((task_id + 2))" 'NR == line {print; exit}' "$TASKS_FILE")"
[[ -n "$record" ]] || { echo "Error: no task row for index ${task_id}" >&2; exit 1; }
IFS=$'\t' read -r listed_id cell_type chromosome mode permutation model_label covariate_bin run_label <<< "$record"
[[ "$listed_id" == "$task_id" ]] || { echo "Error: task IDs are not contiguous" >&2; exit 1; }

data_dir="${RASQUAL_ROOT}/${cell_type}/data"
peak_file="${RASQUAL_ROOT}/${cell_type}/peaks/${chromosome}.peaks.tsv"
vcf_file="${data_dir}/${chromosome}.rasqual.plink_qc.vcf.gz"
sample_file="${RASQUAL_ROOT}/${cell_type}/samples.qc.txt"
counts_bin="${data_dir}/counts.mtx.bin"
size_bin="${data_dir}/size_factors.mtx.bin"
out_dir="${OUTPUT_ROOT}/${cell_type}/${run_label}"
output_file="${out_dir}/rasqual_${cell_type}_${chromosome}_${model_label}.txt"

for required_file in "$peak_file" "$vcf_file" "$sample_file" "$counts_bin" "$size_bin" "$covariate_bin"; do
    [[ -f "$required_file" ]] || { echo "Error: missing ${required_file}" >&2; exit 1; }
done
mkdir -p "$out_dir"
: > "$output_file"

mode_options=()
permutation_options=()
[[ "$mode" == "lead" ]] && mode_options=(-t)
[[ "$mode" == "lead" || "$mode" == "full" ]] || { echo "Error: invalid mode ${mode}" >&2; exit 1; }
[[ "$permutation" == "perm" ]] && permutation_options=(-r)
[[ "$permutation" == "none" || "$permutation" == "perm" ]] || { echo "Error: invalid permutation ${permutation}" >&2; exit 1; }

sample_count="$(wc -l < "$sample_file")"
threads="${SLURM_CPUS_PER_TASK:-8}"

echo "Running ${cell_type} ${chromosome} ${run_label}."
while IFS=$'\t' read -r peak_chr peak_start peak_end peak_id rasqual_index; do
    peak_midpoint=$(((peak_start + peak_end) / 2))
    cis_start=$((peak_midpoint - 10000))
    ((cis_start < 1)) && cis_start=1
    cis_end=$((peak_midpoint + 10000))
    n_cis_variants="$(tabix "$vcf_file" "${peak_chr}:${cis_start}-${cis_end}" | wc -l)"
    n_peak_variants="$(tabix "$vcf_file" "${peak_chr}:${peak_start}-${peak_end}" | wc -l)"
    ((n_cis_variants > 0)) || continue

    tabix "$vcf_file" "${peak_chr}:${cis_start}-${cis_end}" \
        | "$RASQUAL_BIN" \
            -y "$counts_bin" \
            -k "$size_bin" \
            -x "$covariate_bin" \
            -l "$n_cis_variants" \
            -m "$n_peak_variants" \
            -n "$sample_count" \
            -j "$rasqual_index" \
            -s "$peak_start" \
            -e "$peak_end" \
            -f "$peak_id" \
            -z --forced --n-threads "$threads" \
            "${mode_options[@]}" "${permutation_options[@]}" \
            >> "$output_file"
done < <(tail -n +2 "$peak_file")

echo "RASQUAL task completed: ${output_file}"
