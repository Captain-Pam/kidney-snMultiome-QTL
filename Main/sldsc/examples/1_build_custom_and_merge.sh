#!/usr/bin/env bash
# Purpose:
#   One annotation, end to end: build custom LD scores from an hg19 BED and
#   merge them with one baseline model. This is a thin wrapper around the two
#   pipeline scripts, kept so a reader can run the workflow once without
#   assembling a manifest.
#
# Inputs (environment variables):
#   BED_FILE        hg19 BED.GZ to annotate. Leave empty to skip the LD score
#                   step and only merge custom files that already exist.
#   CUSTOM_NAME     Annotation column name written into the merged files.
#   CUSTOM_PREFIX   Output prefix for the custom LD scores.
#   MERGED_PREFIX   Output prefix for the merged custom + baseline LD scores.
#   BASELINE_MODEL  baseline_v1_2 or baselineLD_v2_2 (default: baseline_v1_2).
#
# Outputs:
#   <CUSTOM_PREFIX>.<chr>.annot.gz / .l2.ldscore.gz / .l2.M / .l2.M_5_50
#   <MERGED_PREFIX>.<chr>.annot.gz / .l2.ldscore.gz / .l2.M / .l2.M_5_50
#
# Example:
#   WORK="$PWD/example_run"
#   BED_FILE=Main/sldsc/examples/PTS.caqtl_peaks.hg19.w0.bed.gz \
#   CUSTOM_NAME=PTS_caqtl_peaks \
#   CUSTOM_PREFIX="$WORK/custom/PTS_caqtl_peaks" \
#   MERGED_PREFIX="$WORK/baseline_v1_2/PTS_caqtl_peaks" \
#   BASELINE_MODEL=baseline_v1_2 \
#   bash Main/sldsc/examples/1_build_custom_and_merge.sh

set -euo pipefail

_here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${_here%/Main/*}"
[ -f "${REPO_ROOT}/config.sh" ] && . "${REPO_ROOT}/config.sh"

SLDSC_DIR="${_here%/examples}"

BED_FILE="${BED_FILE:-}"
CUSTOM_NAME="${CUSTOM_NAME:-custom}"
CUSTOM_PREFIX="${CUSTOM_PREFIX:-}"
MERGED_PREFIX="${MERGED_PREFIX:-}"
BASELINE_MODEL="${BASELINE_MODEL:-baseline_v1_2}"
REF_DIR="${LDSC_REF_DIR:-data/reference/ldsc}"
RSCRIPT="${RSCRIPT_BIN:-Rscript}"

if [[ -z "$CUSTOM_PREFIX" || -z "$MERGED_PREFIX" ]]; then
    echo "Error: CUSTOM_PREFIX and MERGED_PREFIX are required." >&2
    exit 1
fi

# The two baselines ship under their own directories and file prefixes. Only
# this choice distinguishes the cell-type-prioritization branch from the
# heritability-enrichment branch; the regression itself is identical.
case "$BASELINE_MODEL" in
    baseline_v1_2)
        baseline_dir="${REF_DIR}/1000G_Phase3_EUR_baseline_v1.2_ldscores"
        baseline_prefix="baseline";;
    baselineLD_v2_2)
        baseline_dir="${REF_DIR}/1000G_Phase3_EUR_baselineLD_v2.2_ldscores"
        baseline_prefix="baselineLD";;
    *)
        echo "Error: BASELINE_MODEL must be baseline_v1_2 or baselineLD_v2_2." >&2
        exit 1;;
esac

# Step 1 is skipped when the custom LD scores already exist, so the same custom
# build can be merged with the second baseline without being recomputed.
if [[ -n "$BED_FILE" ]]; then
    echo "[INFO] building custom LD scores from ${BED_FILE}"
    bash "${SLDSC_DIR}/annotation/3_make_annot_and_ldscores.sh" \
        --bed_file "$BED_FILE" \
        --out_prefix "$CUSTOM_PREFIX"
else
    echo "[INFO] BED_FILE empty: reusing existing custom LD scores at ${CUSTOM_PREFIX}"
fi

echo "[INFO] merging with ${BASELINE_MODEL}"
"$RSCRIPT" "${SLDSC_DIR}/h2/1_merge_ldscores.R" \
    --custom_prefix "$CUSTOM_PREFIX" \
    --merged_prefix "$MERGED_PREFIX" \
    --custom_name "$CUSTOM_NAME" \
    --baseline_dir "$baseline_dir" \
    --baseline_prefix "$baseline_prefix"

echo "[DONE] merged LD scores at ${MERGED_PREFIX}"
