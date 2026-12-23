#!/usr/bin/env bash
# Purpose: run one single-cell caQTL MESC h2med task from the LDSC-munged GWAS
# manifest.
# Input:
#   - first positional argument: h2med_run_id from
#     13_mesc/5_h2med_ldsc_munged/0_config/
#       singlecell_caqtl_ldsc_munged_h2med_manifest.tsv
# Output:
#   - h2med outputs under
#     13_mesc/5_h2med_ldsc_munged/{1_per_celltype,2_joint_12celltypes}/
# Example:
#   bash 3_mesc_indiv/4_h2med_ldsc_munged/2_run_singlecell_caqtl_ldsc_munged_h2med_from_manifest.sh 1

set -euo pipefail
# Paths come from config.sh; set them there, or in the environment, before running.
_mesc_code_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../.." && pwd)"
. "${_mesc_code_dir}/config.sh"

H2MED_RUN_ID="${1:?Need h2med_run_id as the first positional argument}"

ROOT_CODE_DIR="${MESC_CODE_DIR}/caqtl"
ROOT_RESULT_DIR="${MESC_CAQTL_DIR}/13_mesc"

PYTHON_BIN="${MESC_PYTHON}"
RUN_MESC="${MESC_DIR}/run_mesc.py"
MESC_DATA_DIR="${MESC_DIR}/data"

MANIFEST="${ROOT_RESULT_DIR}/5_h2med_ldsc_munged/0_config/singlecell_caqtl_ldsc_munged_h2med_manifest.tsv"
REF_LD_CHR_PREFIX="${MESC_DATA_DIR}/baselineLD_v2.0_pruned/baselineLD."
W_LD_CHR_PREFIX="${MESC_DATA_DIR}/1000G_Phase3_weights_hm3_no_MHC/weights.hm3_noMHC."
FRQFILE_CHR_PREFIX="${MESC_DATA_DIR}/frq_common/1000G.EUR.QC."

read_manifest_row() {
  local run_id="${1:?Need run_id}"
  awk -F '\t' -v run_id="${run_id}" '
    NR == 1 {
      for (i = 1; i <= NF; i++) {
        idx[$i] = i
      }
      next
    }
    $idx["h2med_run_id"] == run_id {
      print $idx["result_type"] "\t" \
        $idx["panel_label"] "\t" \
        $idx["trait_label"] "\t" \
        $idx["gwas_sumstat"] "\t" \
        $idx["exp_chr_prefix"] "\t" \
        $idx["out_dir"] "\t" \
        $idx["out_prefix"]
      exit
    }
  ' "${MANIFEST}"
}

if [[ ! -f "${MANIFEST}" ]]; then
  echo "Manifest does not exist: ${MANIFEST}" >&2
  exit 1
fi

manifest_row="$(read_manifest_row "${H2MED_RUN_ID}")"
if [[ -z "${manifest_row}" ]]; then
  echo "No manifest row found for h2med_run_id=${H2MED_RUN_ID}" >&2
  exit 1
fi

IFS=$'\t' read -r RESULT_TYPE PANEL_LABEL TRAIT_LABEL GWAS_SUMSTAT EXP_CHR_PREFIX OUT_DIR OUT_PREFIX <<< "${manifest_row}"

mkdir -p "${OUT_DIR}"

if [[ ! -f "${GWAS_SUMSTAT}" ]]; then
  echo "Missing GWAS sumstats: ${GWAS_SUMSTAT}" >&2
  exit 1
fi

for chr in {1..22}; do
  chr_prefix="${EXP_CHR_PREFIX//@/${chr}}"
  if [[ ! -f "${chr_prefix}.expscore.gz" ]]; then
    echo "Missing expscore for ${PANEL_LABEL} chr${chr}: ${chr_prefix}.expscore.gz" >&2
    exit 1
  fi
done

if [[ -f "${OUT_PREFIX}.all.h2med" ]]; then
  echo "Output already exists for run_id=${H2MED_RUN_ID}; skipping"
  echo "Existing output: ${OUT_PREFIX}.all.h2med"
  exit 0
fi

echo "Running LDSC-munged single-cell caQTL MESC h2med"
echo "Run ID: ${H2MED_RUN_ID}"
echo "Result type: ${RESULT_TYPE}"
echo "Panel: ${PANEL_LABEL}"
echo "Trait: ${TRAIT_LABEL}"
echo "GWAS: ${GWAS_SUMSTAT}"
echo "Expscore prefix: ${EXP_CHR_PREFIX}"
echo "Output prefix: ${OUT_PREFIX}"

"${PYTHON_BIN}" "${RUN_MESC}" \
  --h2med "${GWAS_SUMSTAT}" \
  --exp-chr "${EXP_CHR_PREFIX}" \
  --ref-ld-chr "${REF_LD_CHR_PREFIX}" \
  --w-ld-chr "${W_LD_CHR_PREFIX}" \
  --frqfile-chr "${FRQFILE_CHR_PREFIX}" \
  --out "${OUT_PREFIX}"

test -f "${OUT_PREFIX}.all.h2med"
test -f "${OUT_PREFIX}.categories.h2med"
