#!/usr/bin/env bash
# Paths for the MESC workflow. Set these to your own before running anything.
#
# Shell scripts source this file. The R and Python scripts read the same names
# from the environment, so export them (sourcing this file does) or set them in
# your submission script.
#
# MESC_CODE_DIR defaults to the directory holding this file, so the scripts find
# each other without configuration.

MESC_CODE_DIR="${MESC_CODE_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"

# --- Per-modality inputs and results ----------------------------------------
# Each holds the QTL pipeline's own outputs that this workflow reads
# (expression or peak BEDs, covariates, PEER factors) and a 13_mesc/ directory
# that it writes into.
MESC_EQTL_DIR="${MESC_EQTL_DIR:-/path/to/eqtl}"
MESC_CAQTL_DIR="${MESC_CAQTL_DIR:-/path/to/caqtl}"

# --- Software ----------------------------------------------------------------
# MESC_DIR is a checkout of https://github.com/douglasyao/mesc and holds
# run_mesc.py, meta_analyze_weights.py, gcta_nr_robust and data/.
MESC_DIR="${MESC_DIR:-/path/to/mesc}"
PLINK_BIN="${PLINK_BIN:-/path/to/plink}"
MESC_PYTHON="${MESC_PYTHON:-/path/to/python2.7}"
MESC_PYTHON3="${MESC_PYTHON3:-/path/to/python3}"
MESC_RSCRIPT="${MESC_RSCRIPT:-/path/to/Rscript}"

# --- Reference data ----------------------------------------------------------
# Panels by build and population, e.g. ${MESC_PANEL_DIR}/hg38/EUR_ref_rsid/chrN
MESC_PANEL_DIR="${MESC_PANEL_DIR:-/path/to/1000g}"
# dbSNP tables used to rename variants to rsIDs
MESC_DBSNP_DIR="${MESC_DBSNP_DIR:-/path/to/dbsnp}"
# LDSC files, including the munged GWAS summary statistics under sumstats/
MESC_LDSC_DIR="${MESC_LDSC_DIR:-/path/to/ldsc}"
# Study genotypes, PLINK binary
MESC_GENOTYPE_DIR="${MESC_GENOTYPE_DIR:-/path/to/genotypes}"

# --- Scratch -----------------------------------------------------------------
# MESC writes per-feature genotype subsets here, so point it at local scratch
# with room to spare and outside any shared or version-controlled directory.
MESC_TMP_DIR="${MESC_TMP_DIR:-/path/to/scratch}"

export MESC_CODE_DIR MESC_EQTL_DIR MESC_CAQTL_DIR
export MESC_DIR PLINK_BIN MESC_PYTHON MESC_PYTHON3 MESC_RSCRIPT
export MESC_PANEL_DIR MESC_DBSNP_DIR MESC_LDSC_DIR MESC_GENOTYPE_DIR MESC_TMP_DIR
