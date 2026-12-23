#!/usr/bin/env bash
# Purpose:
#   Run one S-LDSC regression against merged LD scores built by
#   1_build_custom_and_merge.sh. A thin wrapper around h2/2_run_sldsc.sh.
#
# Inputs (environment variables):
#   SUMSTATS        LDSC .sumstats.gz for one trait.
#   MERGED_PREFIX   Merged custom + baseline LD score prefix.
#   OUT_PREFIX      Output prefix for the .results and .log files.
#
# Outputs:
#   <OUT_PREFIX>.results
#   <OUT_PREFIX>.log
#
# Example:
#   WORK="$PWD/example_run"
#   SUMSTATS=data/sldsc/sumstats/eGFR.sumstats.gz \
#   MERGED_PREFIX="$WORK/baseline_v1_2/PTS_caqtl_peaks" \
#   OUT_PREFIX="$WORK/results/eGFR/baseline_v1_2/PTS_caqtl_peaks" \
#   bash Main/sldsc/examples/2_run_sldsc.sh
#
# The command is the same for both baselines. To get the other branch, point
# MERGED_PREFIX at the LD scores merged with the other baseline model and
# change OUT_PREFIX. Nothing else changes.

set -euo pipefail

_here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${_here%/Main/*}"
[ -f "${REPO_ROOT}/config.sh" ] && . "${REPO_ROOT}/config.sh"

SLDSC_DIR="${_here%/examples}"

SUMSTATS="${SUMSTATS:-}"
MERGED_PREFIX="${MERGED_PREFIX:-}"
OUT_PREFIX="${OUT_PREFIX:-}"

if [[ -z "$SUMSTATS" || -z "$MERGED_PREFIX" || -z "$OUT_PREFIX" ]]; then
    echo "Error: SUMSTATS, MERGED_PREFIX and OUT_PREFIX are required." >&2
    exit 1
fi

bash "${SLDSC_DIR}/h2/2_run_sldsc.sh" \
    --sumstats "$SUMSTATS" \
    --merged_prefix "$MERGED_PREFIX" \
    --out_prefix "$OUT_PREFIX"
