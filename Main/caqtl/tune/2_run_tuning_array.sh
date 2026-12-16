#!/usr/bin/env bash
# Purpose: Run one lead-mode RASQUAL covariate-tuning task.
# Inputs:  tune/tuning_tasks.tsv, SLURM_ARRAY_TASK_ID and TASK_OFFSET.
# Outputs: tune/output/<cell_type>/<model>/ chromosome-level RASQUAL results.
# Run:     bash tune/1_make_tuning_tasks.sh   # prints the sbatch commands to use
#
# Do not submit this as one array. The sweep is 3,696 tasks, more than any
# cluster's default MaxArraySize (Slurm's own default is 1001), so a single
# --array=0-3695 is refused with
#
#   sbatch: error: Batch job submission failed: Invalid job array specification
#
# 1_make_tuning_tasks.sh reads the limit from Slurm and prints one submission
# per batch; the work is delegated to run/2_run_rasqual_array.sh, which adds
# TASK_OFFSET to SLURM_ARRAY_TASK_ID to get the global task index.

#SBATCH --job-name=caqtl_tune
#SBATCH --cpus-per-task=8
#SBATCH --mem=40G
#SBATCH --time=3-00:00:00
#SBATCH --output=tune/tune_%A_%a.out
#SBATCH --error=tune/tune_%A_%a.err
#
# Partition and account are site-specific and are not set here; pass them on
# the sbatch command line, or via the repository config (see config.example.sh).

set -euo pipefail

export TASKS_FILE="tune/tuning_tasks.tsv"
export OUTPUT_ROOT="tune/output"
bash run/2_run_rasqual_array.sh
