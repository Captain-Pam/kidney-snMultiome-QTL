#!/usr/bin/env bash
# Purpose: Build final observed, permutation and full-mode RASQUAL tasks.
# Inputs:  ordered RASQUAL inputs under prepare_data/output/rasqual/.
# Outputs: run/final_tasks.tsv.
# Run:     bash run/1_make_tasks.sh

set -euo pipefail

_here="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
REPO_ROOT="${_here%/Main/*}"
[ -f "${REPO_ROOT}/config.sh" ] && . "${REPO_ROOT}/config.sh"

RASQUAL_ROOT="prepare_data/output/rasqual"
TASK_FILE="${TASKS_FILE:-run/final_tasks.tsv}"
# Covariate model used for the final run, as prepared by prepare_data/. One
# setting is applied to all cell types; see README.md.
MODEL_LABEL="${CAQTL_MODEL_LABEL:-final_peer2_pc0}"
COVARIATE_BIN="${CAQTL_COVARIATE_BIN:-covar_final_peer2_pc0.bin}"
CELL_TYPES=(CNT_CD_PC DCT DTL_ATL EC IC Immune PEC PTS Podocyte Stromal TAL injPT)
RUN_SPECS=(
    "lead:none:lead_observed"
    "lead:perm:lead_perm1"
    "lead:perm:lead_perm2"
    "full:none:full_observed"
)

printf 'task_id\tcell_type\tchromosome\tmode\tpermutation\tmodel_label\tcovariate_bin\trun_label\n' > "$TASK_FILE"
task_count=0
for cell_type in "${CELL_TYPES[@]}"; do
    covariate="${RASQUAL_ROOT}/${cell_type}/data/${COVARIATE_BIN}"
    for chromosome_number in {1..22}; do
        chromosome="chr${chromosome_number}"
        for run_spec in "${RUN_SPECS[@]}"; do
            IFS=: read -r mode permutation run_label <<< "$run_spec"
            printf '%d\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
                "$task_count" "$cell_type" "$chromosome" "$mode" "$permutation" \
                "$MODEL_LABEL" "$covariate" "$run_label" >> "$TASK_FILE"
            task_count=$((task_count + 1))
        done
    done
done

echo "Wrote ${task_count} final tasks to ${TASK_FILE}."

# A job array cannot be larger than the scheduler's MaxArraySize, which differs
# between sites, so it is read from Slurm rather than assumed. Set
# MAX_ARRAY_SIZE only to override it, or where scontrol is not reachable.
# MaxArraySize is a count, so one array holds at most that many tasks.
max_array="${MAX_ARRAY_SIZE:-}"
if [ -z "$max_array" ]; then
    max_array="$(scontrol show config 2>/dev/null |
                 awk -F'=' '/^MaxArraySize/ {gsub(/[^0-9]/, "", $2); print $2; exit}' || true)"
    source_note="read from Slurm"
else
    source_note="from MAX_ARRAY_SIZE"
fi
if [ -z "$max_array" ]; then
    max_array="$task_count"
    source_note="unknown, assuming no limit; set MAX_ARRAY_SIZE if sbatch rejects this"
fi

throttle="${ARRAY_THROTTLE:-}"
partition="${SLURM_HIMEM_PARTITION:-${SLURM_CPU_PARTITION:-standard}}"
suffix=""
[ -n "$throttle" ] && suffix="%${throttle}"

echo
echo "Submit with (MaxArraySize ${max_array}, ${source_note}):"
if [ "$task_count" -le "$max_array" ]; then
    # Fits in one array: no offset needed.
    echo "  sbatch --partition=${partition} --array=0-$((task_count - 1))${suffix} \\"
    echo "      run/2_run_rasqual_array.sh"
else
    # Too long for one array. MaxArraySize caps the array *index*, so the later
    # tasks cannot be reached by shifting the range; each batch instead starts
    # at index 0 and passes its first task as TASK_OFFSET.
    offset=0
    while [ "$offset" -lt "$task_count" ]; do
        remaining=$((task_count - offset))
        size=$(( remaining < max_array ? remaining : max_array ))
        echo "  TASK_OFFSET=${offset} sbatch --partition=${partition} \\"
        echo "      --array=0-$((size - 1))${suffix} run/2_run_rasqual_array.sh"
        offset=$((offset + size))
    done
fi
