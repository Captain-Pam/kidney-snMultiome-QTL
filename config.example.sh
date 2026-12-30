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
# run without a config.sh. Create a config.sh to point the scheduler at your
# partitions or to change an analysis threshold without editing the scripts.
#
# Two stages are configured separately and read nothing from this file:
# Main/mesc/ has its own config.sh, and Main/s2f_models/ its own
# config.example.sh for the sequence-to-function models, which need reference
# genomes and model checkpoints.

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
# Main/susie/caqtl_finemapping/ builds LD from reference genotypes rather than
# from the blocks above, so it needs the panel as a PLINK prefix in the same
# build: <prefix>.bed, .bim and .fam. The second column of the .bim has to carry
# positional IDs, which is what the variants are matched on.
export KGP_PLINK_PREFIX=data/reference/1kgp/hg38_eur
# Result root for that stage, shared by all four of its steps.
export CAQTL_SUSIE_DIR=data/caqtl_susie_1kgp_hg38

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

# ─── S-LDSC and GWAS munging ──────────────────────────────────────────────────
# LDSC runs on Python 2.7. This study used a source checkout rather than the
# v1.0.0 release. Point LDSC_DIR at a checkout of
# https://github.com/bulik/ldsc (it holds ldsc.py, make_annot.py and
# munge_sumstats.py) and LDSC_PYTHON at the interpreter of envs/ldsc.yml.
export LDSC_DIR=software/ldsc
export LDSC_PYTHON=python
# Rscript used by the shell wrappers that call R scripts. Also read by
# Main/peak_gene_linkage/ and Main/sctwas/.
export RSCRIPT_BIN=Rscript
# One directory holding the reference bundles LDSC distributes. The file names
# expected under it are listed in Main/sldsc/README.md.
export LDSC_REF_DIR=data/reference/ldsc
# Regression SNP set passed to ldsc.py --print-snps when building custom LD
# scores: one <prefix>.<chr>.snp per chromosome, taken from the baseline LD
# score files rather than the generic HapMap3 list.
export LDSC_PRINT_SNPS_DIR=data/reference/ldsc/print_snps
export LDSC_PRINT_SNPS_PREFIX=baseline_shared
# Default baseline for Main/sldsc/h2/1_merge_ldscores.R. The cell-type
# prioritization branch passes --baseline_dir for baseline v1.2 instead.
export LDSC_BASELINELD_DIR=data/reference/ldsc/1000G_Phase3_EUR_baselineLD_v2.2_ldscores
# Directory holding bedtools for pybedtools, used by LDSC make_annot.py.
# Leave empty when bedtools is already on PATH.
export BEDTOOLS_DIR=

# ─── PLINK ────────────────────────────────────────────────────────────────────
# PLINK 1.9.
export PLINK_BIN=plink

# ─── Coordinate conversion ────────────────────────────────────────────────────
# UCSC liftOver and the chain used by Main/common/liftover_bed.sh. Peak sets
# are built in hg38 and lifted to hg19 for S-LDSC, whose reference panel and
# baseline models are distributed in hg19.
export LIFTOVER_BIN=liftOver
export LIFTOVER_CHAIN=data/reference/hg38ToHg19.over.chain
