#!/usr/bin/env bash
# Purpose:
#   Liftover hg38 BED annotations to hg19 and export sorted, deduplicated BED files.
#
# Inputs:
#   --in_dir            Input root containing hg38 BED files (for example hg38/w0/.../*.bed.gz).
#   --out_dir           Output root for hg19 BED files.
#   --unmapped_dir      Output root for unmapped BED files.
#   --liftover_bin      UCSC liftOver executable.
#   --chain_file        hg38ToHg19 chain file.
#   --drop_chr_prefix   true/false. If true, remove chr prefix in hg19 output.
#   --chr_keep          Comma-separated chromosomes to keep after normalization.
#   --out_summary       Output TSV with per-file mapping counts.
#
# Outputs:
#   <out_dir>/w0/*/*.bed.gz
#   <unmapped_dir>/w0/*/*.unmapped.bed
#   <out_summary>
#
# Example:
#   bash Main/common/liftover_bed.sh \
#     --in_dir data/sldsc/annotations/hg38 \
#     --out_dir data/sldsc/annotations/hg19 \
#     --unmapped_dir data/sldsc/annotations/liftover_unmapped \
#     --out_summary data/sldsc/annotations/manifest/liftover_summary.tsv

set -euo pipefail

_here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${_here%/Main/*}"
[ -f "${REPO_ROOT}/config.sh" ] && . "${REPO_ROOT}/config.sh"

IN_DIR=""
OUT_DIR=""
UNMAPPED_DIR=""
LIFTOVER_BIN="${LIFTOVER_BIN:-liftOver}"
CHAIN_FILE="${LIFTOVER_CHAIN:-data/reference/hg38ToHg19.over.chain}"
DROP_CHR_PREFIX="true"
CHR_KEEP="1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,X,Y"
OUT_SUMMARY="liftover_summary.tsv"

# Parse CLI arguments.
while [[ $# -gt 0 ]]; do
  case "$1" in
    --in_dir)
      IN_DIR="$2"; shift 2;;
    --out_dir)
      OUT_DIR="$2"; shift 2;;
    --unmapped_dir)
      UNMAPPED_DIR="$2"; shift 2;;
    --liftover_bin)
      LIFTOVER_BIN="$2"; shift 2;;
    --chain_file)
      CHAIN_FILE="$2"; shift 2;;
    --drop_chr_prefix)
      DROP_CHR_PREFIX="$2"; shift 2;;
    --chr_keep)
      CHR_KEEP="$2"; shift 2;;
    --out_summary)
      OUT_SUMMARY="$2"; shift 2;;
    -h|--help)
      sed -n '1,44p' "$0"
      exit 0;;
    *)
      echo "[ERROR] Unknown argument: $1" >&2
      exit 1;;
  esac
done

if [[ -z "$IN_DIR" || -z "$OUT_DIR" ]]; then
  echo "[ERROR] --in_dir and --out_dir are required." >&2
  exit 1
fi
UNMAPPED_DIR="${UNMAPPED_DIR:-${OUT_DIR}_unmapped}"
if [[ ! -d "$IN_DIR" ]]; then
  echo "[ERROR] Input directory does not exist: $IN_DIR" >&2
  exit 1
fi
if ! command -v "$LIFTOVER_BIN" >/dev/null 2>&1 && [[ ! -x "$LIFTOVER_BIN" ]]; then
  echo "[ERROR] liftOver executable not found: $LIFTOVER_BIN" >&2
  exit 1
fi
if [[ ! -f "$CHAIN_FILE" ]]; then
  echo "[ERROR] Chain file not found: $CHAIN_FILE" >&2
  exit 1
fi

mkdir -p "$OUT_DIR" "$UNMAPPED_DIR" "$(dirname "$OUT_SUMMARY")"
printf "input_file\trel_path\toutput_file\tunmapped_file\tn_input_rows\tn_mapped_rows\tn_output_rows\tn_unmapped_rows\tdrop_chr_prefix\n" > "$OUT_SUMMARY"

# Enumerate every hg38 BED once so all annotation types follow the same liftover path.
mapfile -t FILES < <(find "$IN_DIR" -type f -name '*.bed.gz' | sort)
if [[ ${#FILES[@]} -eq 0 ]]; then
  echo "[WARN] No input BED files found under: $IN_DIR"
  exit 0
fi

for IN_FILE in "${FILES[@]}"; do
  REL_PATH="${IN_FILE#${IN_DIR}/}"
  OUT_FILE="${OUT_DIR}/${REL_PATH%.gz}"
  UNMAPPED_FILE="${UNMAPPED_DIR}/${REL_PATH%.gz}.unmapped.bed"

  mkdir -p "$(dirname "$OUT_FILE")" "$(dirname "$UNMAPPED_FILE")"

  TMP_IN="$(mktemp "${TMPDIR:-/tmp}/v2_lo_in.XXXXXX.bed")"
  TMP_MAPPED="$(mktemp "${TMPDIR:-/tmp}/v2_lo_mapped.XXXXXX.bed")"
  TMP_NORM="$(mktemp "${TMPDIR:-/tmp}/v2_lo_norm.XXXXXX.bed")"

  zcat "$IN_FILE" > "$TMP_IN"
  "$LIFTOVER_BIN" "$TMP_IN" "$CHAIN_FILE" "$TMP_MAPPED" "$UNMAPPED_FILE"

  # Store hg19 BED files without chr prefix to match the downstream LDSC convention.
  if [[ "$DROP_CHR_PREFIX" == "true" ]]; then
    awk 'BEGIN{OFS="\t"} {sub(/^chr/, "", $1); if ($1 == "M") $1 = "MT"; print $1, $2, $3}' "$TMP_MAPPED" > "$TMP_NORM"
  else
    cp "$TMP_MAPPED" "$TMP_NORM"
  fi

  awk -v keep_csv="$CHR_KEEP" '
    BEGIN{
      OFS="\t"
      n=split(keep_csv, a, ",")
      for (i=1; i<=n; i++) keep[a[i]]=1
    }
    keep[$1] == 1 {print $1, $2, $3}
  ' "$TMP_NORM" | sort -k1,1 -k2,2n -k3,3n | uniq > "$OUT_FILE"

  gzip -f "$OUT_FILE"

  # Record per-file mapping counts for later QC aggregation.
  N_IN="$(wc -l < "$TMP_IN" | awk '{print $1}')"
  N_MAPPED="$(wc -l < "$TMP_MAPPED" | awk '{print $1}')"
  N_OUT="$(zcat "${OUT_FILE}.gz" | wc -l | awk '{print $1}')"
  N_UNMAPPED="$(awk '!/^#/{c++} END{print c+0}' "$UNMAPPED_FILE")"

  printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
    "$IN_FILE" "$REL_PATH" "${OUT_FILE}.gz" "$UNMAPPED_FILE" "$N_IN" "$N_MAPPED" "$N_OUT" "$N_UNMAPPED" "$DROP_CHR_PREFIX" >> "$OUT_SUMMARY"

  rm -f "$TMP_IN" "$TMP_MAPPED" "$TMP_NORM"
done

echo "[DONE] Liftover hg38->hg19 finished."
echo "Output dir: ${OUT_DIR}"
echo "Summary: ${OUT_SUMMARY}"
