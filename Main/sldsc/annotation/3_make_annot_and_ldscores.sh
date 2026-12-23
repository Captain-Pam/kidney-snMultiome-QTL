#!/usr/bin/env bash
# Purpose:
#   Run LDSC make_annot + ldsc --l2 for one v2 BED annotation across chr1-22.
#
# Inputs:
#   --bed_file      Input BED.GZ file in hg19.
#   --out_prefix    Output prefix for chr-wise annot/ldscore files.
#   --python_bin    Python 2.7 executable of the ldsc environment (envs/ldsc.yml).
#   --ldsc_dir      LDSC script directory (contains make_annot.py and ldsc.py).
#   --bedtools_dir  Directory containing bedtools/sortBed for pybedtools.
#   --ref_dir       LDSC reference root directory.
#   --print_snps_dir     Directory containing per-chromosome regression SNP lists.
#   --print_snps_prefix  File prefix for regression SNP lists. Default: baseline_shared.
#   --chroms        Chromosomes list (comma-separated). Default: 1..22.
#
# Outputs:
#   <out_prefix>.<chr>.annot.gz
#   <out_prefix>.<chr>.l2.ldscore.gz
#   <out_prefix>.<chr>.l2.M
#   <out_prefix>.<chr>.l2.M_5_50
#
# Example:
#   bash Main/sldsc/annotation/3_make_annot_and_ldscores.sh \
#     --bed_file data/sldsc/annotations/hg19/w0/caqtl_peaks/PTS.bed.gz \
#     --out_prefix data/sldsc/ldscores/custom/hg19/w0/caqtl_peaks/PTS/PTS
#
# Run once per annotation set and cell type. The reported analysis used six
# annotation sets across twelve cell types, so 72 runs in all.

set -euo pipefail

_here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${_here%/Main/*}"
[ -f "${REPO_ROOT}/config.sh" ] && . "${REPO_ROOT}/config.sh"

BED_FILE=""
OUT_PREFIX=""
PYTHON_BIN="${LDSC_PYTHON:-python}"
LDSC_DIR="${LDSC_DIR:-software/ldsc}"
BEDTOOLS_DIR="${BEDTOOLS_DIR:-}"
REF_DIR="${LDSC_REF_DIR:-data/reference/ldsc}"
PRINT_SNPS_DIR="${LDSC_PRINT_SNPS_DIR:-data/reference/ldsc/print_snps}"
PRINT_SNPS_PREFIX="${LDSC_PRINT_SNPS_PREFIX:-baseline_shared}"
CHROMS="1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --bed_file)
      BED_FILE="$2"; shift 2;;
    --out_prefix)
      OUT_PREFIX="$2"; shift 2;;
    --python_bin)
      PYTHON_BIN="$2"; shift 2;;
    --ldsc_dir)
      LDSC_DIR="$2"; shift 2;;
    --bedtools_dir)
      BEDTOOLS_DIR="$2"; shift 2;;
    --ref_dir)
      REF_DIR="$2"; shift 2;;
    --print_snps_dir)
      PRINT_SNPS_DIR="$2"; shift 2;;
    --print_snps_prefix)
      PRINT_SNPS_PREFIX="$2"; shift 2;;
    --chroms)
      CHROMS="$2"; shift 2;;
    -h|--help)
      sed -n '1,56p' "$0"
      exit 0;;
    *)
      echo "[ERROR] Unknown argument: $1" >&2
      exit 1;;
  esac
done

if [[ -z "$BED_FILE" || -z "$OUT_PREFIX" ]]; then
  echo "[ERROR] Required arguments: --bed_file --out_prefix" >&2
  exit 1
fi
if [[ ! -f "$BED_FILE" ]]; then
  echo "[ERROR] BED file not found: $BED_FILE" >&2
  exit 1
fi
# PYTHON_BIN may be a bare command resolved through PATH or an absolute path.
if ! command -v "$PYTHON_BIN" >/dev/null 2>&1 && [[ ! -x "$PYTHON_BIN" ]]; then
  echo "[ERROR] python executable not found: $PYTHON_BIN" >&2
  exit 1
fi
if [[ ! -f "$LDSC_DIR/make_annot.py" || ! -f "$LDSC_DIR/ldsc.py" ]]; then
  echo "[ERROR] LDSC scripts not found under: $LDSC_DIR" >&2
  exit 1
fi
# BEDTOOLS_DIR is prepended to PATH below. When it is empty, bedtools and
# sortBed have to be on PATH already.
if [[ -n "$BEDTOOLS_DIR" ]]; then
  if [[ ! -x "$BEDTOOLS_DIR/bedtools" || ! -x "$BEDTOOLS_DIR/sortBed" ]]; then
    echo "[ERROR] bedtools/sortBed not found under: $BEDTOOLS_DIR" >&2
    exit 1
  fi
elif ! command -v bedtools >/dev/null 2>&1 || ! command -v sortBed >/dev/null 2>&1; then
  echo "[ERROR] bedtools/sortBed not on PATH and BEDTOOLS_DIR is empty" >&2
  exit 1
fi

mkdir -p "$(dirname "$OUT_PREFIX")"
# make_annot.py reaches bedtools through pybedtools. Leave BEDTOOLS_DIR
# empty when bedtools is already on PATH.
if [[ -n "$BEDTOOLS_DIR" ]]; then
  export PATH="${BEDTOOLS_DIR}:${PATH}"
fi

# make_annot.py constructs BIM intervals as chrN; normalize BED chromosomes so
# hg19 inputs without chr prefix still intersect correctly.
TMP_BED_CHR="$(mktemp "${TMPDIR:-/tmp}/ldsc_v2_bed_chr.XXXXXX.bed")"
trap 'rm -f "$TMP_BED_CHR"' EXIT
if [[ "$BED_FILE" == *.gz ]]; then
  zcat "$BED_FILE" | awk 'BEGIN{OFS="\t"} {c=$1; if (c !~ /^chr/) c="chr" c; print c, $2, $3}' > "$TMP_BED_CHR"
else
  cat "$BED_FILE" | awk 'BEGIN{OFS="\t"} {c=$1; if (c !~ /^chr/) c="chr" c; print c, $2, $3}' > "$TMP_BED_CHR"
fi

IFS=',' read -r -a CHR_ARR <<< "$CHROMS"
for CHR in "${CHR_ARR[@]}"; do
  BIM_FILE="$REF_DIR/1000G_Phase3_EUR_plinkfiles/1000G.EUR.QC.${CHR}.bim"
  BFILE_PREFIX="$REF_DIR/1000G_Phase3_EUR_plinkfiles/1000G.EUR.QC.${CHR}"
  PRINT_SNPS_FILE="${PRINT_SNPS_DIR}/${PRINT_SNPS_PREFIX}.${CHR}.snp"
  ANNOT_FILE="${OUT_PREFIX}.${CHR}.annot.gz"
  OUT_CHR_PREFIX="${OUT_PREFIX}.${CHR}"

  if [[ ! -f "$BIM_FILE" ]]; then
    echo "[ERROR] Missing BIM file: $BIM_FILE" >&2
    exit 1
  fi
  if [[ ! -f "$PRINT_SNPS_FILE" ]]; then
    echo "[ERROR] Missing print-snps file: $PRINT_SNPS_FILE" >&2
    exit 1
  fi
  # Map the BED annotation onto this chromosome's reference SNPs: one row per
  # reference SNP, flagging whether it falls in the annotation.
  echo "[INFO] CHR=${CHR} make_annot"
  "$PYTHON_BIN" "$LDSC_DIR/make_annot.py" \
    --bed-file "$TMP_BED_CHR" \
    --bimfile "$BIM_FILE" \
    --annot-file "$ANNOT_FILE"
  # Annotation-specific LD scores for this annotation.
  # --ld-wind-cm 1 matches the window used by baseline v1.2 and baselineLD
  # v2.2, so the custom and baseline LD scores are defined the same way.
  # --print-snps takes the shared regression SNP set extracted from the
  # baseline .l2.ldscore.gz files rather than the generic hm.<chr>.snp list,
  # so custom and baseline LD scores cover one SNP universe.
  # --thin-annot requires .annot and .bim to be in the same row order, which
  # holds because the .annot file above was built from this same .bim.
  echo "[INFO] CHR=${CHR} ldsc --l2"
  "$PYTHON_BIN" "$LDSC_DIR/ldsc.py" \
    --l2 \
    --bfile "$BFILE_PREFIX" \
    --ld-wind-cm 1 \
    --annot "$ANNOT_FILE" \
    --thin-annot \
    --out "$OUT_CHR_PREFIX" \
    --print-snps "$PRINT_SNPS_FILE"
done

echo "[DONE] make_annot+l2 finished for: $BED_FILE"
