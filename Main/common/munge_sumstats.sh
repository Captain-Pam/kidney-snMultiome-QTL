#!/usr/bin/env bash
set -euo pipefail

_here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${_here%/Main/*}"
[ -f "${REPO_ROOT}/config.sh" ] && . "${REPO_ROOT}/config.sh"
# Purpose:
#   Run LDSC munge_sumstats.py to convert GWAS summary statistics into
#   LDSC-ready .sumstats.gz files.
#
# Inputs:
#   --input           Input GWAS file (.tsv/.tsv.gz)
#   --out_prefix      Output prefix (full path, without extension)
#   --python_bin      Python 2.7 executable of the ldsc environment (envs/ldsc.yml)
#   --munge_py        Path to munge_sumstats.py
#   --merge_alleles   HapMap3 SNP list for allele harmonization
#   --snp             SNP column name (default: SNP)
#   --a1              Effect allele column (default: A1)
#   --a2              Non-effect allele column (default: A2)
#   --p               P-value column (default: P)
#   --n_col           Sample size column (default: N)
#   --signed          Signed statistic and null, e.g. BETA,0 (default: BETA,0)
#
# Outputs:
#   <out_prefix>.sumstats.gz
#   <out_prefix>.log
#
# Example:
#   bash Main/common/munge_sumstats.sh \
#     --input data/gwas/eGFR_EUR_hg19.tsv.gz \
#     --out_prefix data/sldsc/sumstats/eGFR

input=""
out_prefix=""
python_bin="${LDSC_PYTHON:-python}"
munge_py="${LDSC_DIR:-software/ldsc}/munge_sumstats.py"
merge_alleles="${LDSC_REF_DIR:-data/reference/ldsc}/w_hm3.snplist"
snp_col="SNP"
a1_col="A1"
a2_col="A2"
p_col="P"
n_col="N"
signed_col="BETA,0"

while [[ $# -gt 0 ]]; do
  case "$1" in
    --input)
      input="$2"; shift 2;;
    --out_prefix)
      out_prefix="$2"; shift 2;;
    --python_bin)
      python_bin="$2"; shift 2;;
    --munge_py)
      munge_py="$2"; shift 2;;
    --merge_alleles)
      merge_alleles="$2"; shift 2;;
    --snp)
      snp_col="$2"; shift 2;;
    --a1)
      a1_col="$2"; shift 2;;
    --a2)
      a2_col="$2"; shift 2;;
    --p)
      p_col="$2"; shift 2;;
    --n_col)
      n_col="$2"; shift 2;;
    --signed)
      signed_col="$2"; shift 2;;
    -h|--help)
      sed -n '1,48p' "$0"
      exit 0;;
    *)
      echo "Unknown argument: $1" >&2
      exit 1;;
  esac
done

if [[ -z "$input" || -z "$out_prefix" ]]; then
  echo "Error: --input and --out_prefix are required." >&2
  exit 1
fi

if [[ ! -f "$input" ]]; then
  echo "Error: input file not found: $input" >&2
  exit 1
fi
if [[ ! -f "$munge_py" ]]; then
  echo "Error: munge_sumstats.py not found: $munge_py" >&2
  exit 1
fi
if [[ ! -f "$merge_alleles" ]]; then
  echo "Error: merge_alleles snplist not found: $merge_alleles" >&2
  exit 1
fi

mkdir -p "$(dirname "$out_prefix")"

echo "[INFO] Running munge_sumstats.py"
echo "[INFO] input=$input"
echo "[INFO] out_prefix=$out_prefix"
echo "[INFO] merge_alleles=$merge_alleles"

"$python_bin" "$munge_py" \
  --sumstats "$input" \
  --snp "$snp_col" \
  --a1 "$a1_col" \
  --a2 "$a2_col" \
  --p "$p_col" \
  --N-col "$n_col" \
  --signed-sumstats "$signed_col" \
  --merge-alleles "$merge_alleles" \
  --out "$out_prefix"

echo "[INFO] Done: ${out_prefix}.sumstats.gz"
