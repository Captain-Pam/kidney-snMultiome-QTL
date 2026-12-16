# Repository-wide configuration.
#
#   cp config.example.sh config.sh    # then edit for your site
#
# Shell scripts under Main/ locate this file from their own path and source it
# if it exists:
#
#   _here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
#   REPO_ROOT="${_here%/Main/*}"
#   [ -f "${REPO_ROOT}/config.sh" ] && . "${REPO_ROOT}/config.sh"
#
# Every setting below has a default in the scripts themselves, so the pipelines
# run without a config.sh. Create one to point the scheduler at your partitions
# or to change an analysis threshold without editing the scripts.
#
# Main/s2f_models/ has its own config.example.sh for the sequence-to-function
# models, which need reference genomes and model checkpoints.

# ─── Scheduler ────────────────────────────────────────────────────────────────
# Partition names are site-specific. Set these to your own, or drop the sbatch
# headers and run the commands directly.
export SLURM_CPU_PARTITION=standard           # general CPU work
export SLURM_HIMEM_PARTITION=standard         # steps that need more memory
export SLURM_GPU_PARTITION=gpu                # tensorQTL and model scoring
export SLURM_GPU_GRES=gpu:1
export SLURM_ACCOUNT=                         # empty: no --account directive

# Job-array size limit. Normally left empty: the task scripts read MaxArraySize
# from Slurm itself and batch their submissions to fit. Set it only to override
# that, or on a node where scontrol cannot reach the controller.
export MAX_ARRAY_SIZE=
# Concurrently running array tasks (the %N throttle). Empty: no limit.
export ARRAY_THROTTLE=100

# ─── LD reference panel ───────────────────────────────────────────────────────
# Fine-mapping and colocalization need an external LD reference: one
# <chr>_<start>_<end>.gz per block with a matching .npz. Only
# Main/susie/ld_reference/process_LD.R reads this directory; it writes the
# LD_gr.rds index the other scripts use.
#
# The panel must be in the same genome build as the summary statistics being
# fine-mapped. No coordinates are converted anywhere in this pipeline, so a
# panel in another build needs the summary statistics prepared in that build.
export LD_PANEL_DIR=data/reference/ld/1000g_eur_grch38
# Gene models for the colocalization locus plots, in the same build.
export GENE_MODEL=data/reference/gene_model_hg38.rds

# ─── Analysis thresholds ──────────────────────────────────────────────────────
# Minor allele frequency, applied two-sided on min(af, 1 - af). Genotype QC
# already drops MAF <= 0.05, so this is the mapping-stage threshold.
export QTL_MAF=0.05
# cis window half-width in bp for eQTL mapping and assembly.
export EQTL_WINDOW=250000
# Gene- and peak-level FDR for calling eGenes and caPeaks.
export QTL_FDR=0.1
# Posterior probability of a shared causal variant for calling colocalization.
export COLOC_PPH4=0.7
# GWAS sample size passed to coloc for the eGFR meta-analysis.
export GWAS_N=1700000
# Require SuSiE to have converged before a fit is used downstream.
export REQUIRE_SUSIE_CONVERGED=1
