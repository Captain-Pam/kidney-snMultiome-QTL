#!/usr/bin/env bash
set -euo pipefail

_here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${_here%/Main/*}"
[ -f "${REPO_ROOT}/config.sh" ] && . "${REPO_ROOT}/config.sh"

# Purpose:
#   Run one partitioned h2 job using a pre-merged LD score prefix
#   (custom + baseline merged in one prefix).
#
# Inputs:
#   --sumstats       Input .sumstats.gz file
#   --merged_prefix  Merged LD score prefix (without chromosome number)
#   --out_prefix     Output prefix
#   --ldsc_py        Path to ldsc.py
#   --python_bin     Python executable
#   --weights_dir    LDSC weights directory
#   --frq_dir        EUR plinkfiles directory
#
# Outputs:
#   <out_prefix>.results
#   <out_prefix>.log
#
# Example:
#   bash Main/sldsc/h2/2_run_sldsc.sh \
#     --sumstats data/sldsc/sumstats/eGFR.sumstats.gz \
#     --merged_prefix data/sldsc/ldscores/baselineLD_v2.2/hg19/w0/caqtl_peaks/PTS/PTS \
#     --out_prefix data/sldsc/h2/baselineLD_v2.2/eGFR/caqtl_peaks/PTS/PTS
#
# The two analysis branches run the same command and differ only in which
# baseline the merged prefix was built against: baseline v1.2 for cell-type
# prioritization by tau, baselineLD v2.2 for heritability enrichment.

sumstats=""
merged_prefix=""
out_prefix=""
ldsc_py="${LDSC_DIR:-software/ldsc}/ldsc.py"
python_bin="${LDSC_PYTHON:-python}"
weights_dir="${LDSC_REF_DIR:-data/reference/ldsc}/1000G_Phase3_EUR_weights_hm3_no_MHC"
frq_dir="${LDSC_REF_DIR:-data/reference/ldsc}/1000G_Phase3_EUR_plinkfiles"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --sumstats) sumstats="$2"; shift 2;;
    --merged_prefix) merged_prefix="$2"; shift 2;;
    --out_prefix) out_prefix="$2"; shift 2;;
    --ldsc_py) ldsc_py="$2"; shift 2;;
    --python_bin) python_bin="$2"; shift 2;;
    --weights_dir) weights_dir="$2"; shift 2;;
    --frq_dir) frq_dir="$2"; shift 2;;
    -h|--help)
      sed -n '1,44p' "$0"
      exit 0;;
    *)
      echo "Unknown argument: $1" >&2
      exit 1;;
  esac
done

if [[ -z "$sumstats" || -z "$merged_prefix" || -z "$out_prefix" ]]; then
  echo "Error: --sumstats, --merged_prefix, --out_prefix are required." >&2
  exit 1
fi
if [[ ! -f "$sumstats" ]]; then
  echo "Error: sumstats not found: $sumstats" >&2
  exit 1
fi
if [[ ! -f "${merged_prefix}.1.l2.ldscore.gz" ]]; then
  echo "Error: merged LD score not found: ${merged_prefix}.1.l2.ldscore.gz" >&2
  exit 1
fi
if [[ ! -f "${weights_dir}/1.l2.ldscore.gz" ]]; then
  echo "Error: weights file missing: ${weights_dir}/1.l2.ldscore.gz" >&2
  exit 1
fi
if [[ ! -f "${frq_dir}/1000G.EUR.QC.1.frq" ]]; then
  echo "Error: frequency file missing: ${frq_dir}/1000G.EUR.QC.1.frq" >&2
  exit 1
fi

mkdir -p "$(dirname "$out_prefix")"

echo "[INFO] sumstats=$sumstats"
echo "[INFO] merged_prefix=$merged_prefix"
echo "[INFO] out_prefix=$out_prefix"

"$python_bin" "$ldsc_py" \
  --h2 "$sumstats" \
  --ref-ld-chr "${merged_prefix}." \
  --w-ld-chr "${weights_dir}/" \
  --frqfile-chr "${frq_dir}/1000G.EUR.QC." \
  --overlap-annot \
  --print-coefficients \
  --out "$out_prefix"

echo "[INFO] done: ${out_prefix}.results"
