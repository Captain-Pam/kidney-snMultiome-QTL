#!/bin/bash
# Final cis-eQTL run.
#
# Uses a fixed 5 PEER factors for every cell type (the value chosen after
# tuning) and no genotype PCs. Runs two passes with the same covariates:
#   - map_cis.py      permutation pass  (window +/-${EQTL_WINDOW}, MAF >= ${QTL_MAF}) -> q-values
#   - map_nominal.py  nominal pass      (wider window, no MAF filter)
# The nominal pass is deliberately unfiltered; the cis window and the two-sided
# MAF filter are applied by run/assemble_parquet.py, which runs afterwards:
#
#   python run/assemble_parquet.py --maf "${QTL_MAF}" --window "${EQTL_WINDOW}"
#
# Thresholds and partitions come from the repository config (see
# config.example.sh); the defaults below apply when no config.sh exists.
#
# Run from the eqtl/ directory.

_here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="${_here%/Main/*}"
[ -f "${REPO_ROOT}/config.sh" ] && . "${REPO_ROOT}/config.sh"

maf="${QTL_MAF:-0.05}"
window="${EQTL_WINDOW:-250000}"
fdr="${QTL_FDR:-0.1}"
partition="${SLURM_GPU_PARTITION:-gpu}"
gres="${SLURM_GPU_GRES:-gpu:1}"

geno=data/genotype/final_QCed
prep=prepare_data
n_peer=5
gpu="--partition=${partition} --gres=${gres} -c 4 --mem=23000 --time=3-00:00:00"
[ -n "${SLURM_ACCOUNT:-}" ] && gpu="${gpu} --account=${SLURM_ACCOUNT}"

mkdir -p run/outputs

for ct in CNT_CD_PC DCT DTL_ATL EC IC Immune PEC PTS Podocyte Stromal TAL injPT; do
    rna=${prep}/bed/${ct}.expression.bed.gz
    cov=${prep}/peer/${ct}_peer${n_peer}.PEER_covariates.txt,${prep}/covs/covs_${ct}.txt

    sbatch ${gpu} --job-name=cis_${ct} --output=run/outputs/${ct}.cis.out \
        --wrap="source ~/.bashrc && conda activate tensorqtl && \
                python src/map_cis.py --geno ${geno} --rna ${rna} --cov ${cov} \
                    --window ${window} --maf ${maf} --fdr ${fdr} \
                    --out run/outputs/${ct}_cis_df.csv"

    sbatch ${gpu} --job-name=nom_${ct} --output=run/outputs/${ct}.nominal.out \
        --wrap="source ~/.bashrc && conda activate tensorqtl && \
                python src/map_nominal.py --geno ${geno} --rna ${rna} --cov ${cov} \
                    --out run/outputs/${ct}"
done
