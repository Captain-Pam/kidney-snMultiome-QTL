#!/usr/bin/env Rscript
# 1_2_prepare_covariates_for_mesc_indiv.R
# Purpose: convert finalized base covariates and PEER covariates into
#          MESC/GCTA-compatible covariate tables.
# Input:
#   - 3_covariates/covs_{celltype}.txt
#   - 5_peer/{celltype}_peer5.PEER_covariates.txt
#   - 4_bed/{celltype}.expression.bed.gz
#   - 3_final_QCed.fam
# Output:
#   - 13_mesc/2_covariates/{celltype}.mesc_covariates.txt
# Example:
#   Rscript 3_mesc_indiv/1_prepare_inputs/1_2_prepare_covariates_for_mesc_indiv.R --celltype TAL
#   Rscript 3_mesc_indiv/1_prepare_inputs/1_2_prepare_covariates_for_mesc_indiv.R --all

# Paths come from the environment; see config.sh for the full list and defaults.
mesc_path <- function(name) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) {
    stop(sprintf("%s is not set. Source config.sh, or set it yourself.", name), call. = FALSE)
  }
  value
}
suppressPackageStartupMessages({
  library(argparser)
  library(data.table)
})

ROOT_CODE_DIR <- file.path(mesc_path("MESC_CODE_DIR"), "eqtl")
ROOT_RESULT_DIR <- file.path(mesc_path("MESC_EQTL_DIR"), "13_mesc")
source(file.path(ROOT_CODE_DIR, "0_shared", "mesc_prepare_utils.R"))

BED_DIR <- file.path(mesc_path("MESC_EQTL_DIR"), "4_bed")
BASE_COV_DIR <- file.path(mesc_path("MESC_EQTL_DIR"), "3_covariates")
PEER_DIR <- file.path(mesc_path("MESC_EQTL_DIR"), "5_peer")
DEFAULT_OUTDIR <- file.path(ROOT_RESULT_DIR, "2_covariates")
DEFAULT_FAM <- file.path(mesc_path("MESC_GENOTYPE_DIR"), "4_Final_3/plink/3_final_QCed.fam")
ALL_CELLTYPES <- c("CNT_CD_PC", "DCT", "DTL_ATL", "EC", "IC", "Immune", "PEC", "PTS", "injPT", "Podocyte", "Stromal", "TAL")

parser <- arg_parser("Prepare MESC/GCTA-compatible covariate tables from finalized eQTL covariates.")
parser <- add_argument(parser, "--celltype", help = "One cell type name. Ignored when --all is set.", default = NA_character_)
parser <- add_argument(parser, "--all", help = "Process all supported cell types.", flag = TRUE)
parser <- add_argument(parser, "--outdir", help = "Output directory for prepared covariate files.", default = DEFAULT_OUTDIR)
parser <- add_argument(parser, "--fam", help = "FAM file used to keep genotype-matched samples.", default = DEFAULT_FAM)
args <- parse_args(parser)

resolve_celltypes <- function(celltype_arg, run_all) {
  if (isTRUE(run_all)) return(ALL_CELLTYPES)
  if (is.na(celltype_arg) || !nzchar(celltype_arg)) {
    stop("Please provide --celltype or set --all")
  }
  if (!celltype_arg %in% ALL_CELLTYPES) {
    stop(sprintf("Unsupported cell type: %s", celltype_arg))
  }
  celltype_arg
}

read_expression_samples <- function(bed_file) {
  con <- gzfile(bed_file, open = "rt")
  on.exit(close(con), add = TRUE)
  header <- readLines(con, n = 1L)
  strsplit(header, "\t", fixed = TRUE)[[1]][-(1:4)]
}

process_celltype <- function(celltype, fam_ids, outdir) {
  bed_file <- file.path(BED_DIR, sprintf("%s.expression.bed.gz", celltype))
  base_cov_file <- file.path(BASE_COV_DIR, sprintf("covs_%s.txt", celltype))
  peer_cov_file <- file.path(PEER_DIR, sprintf("%s_peer5.PEER_covariates.txt", celltype))
  out_file <- file.path(outdir, sprintf("%s.mesc_covariates.txt", celltype))

  cat(sprintf("\nProcessing %s covariates ...\n", celltype))
  cat(sprintf("  Expression BED: %s\n", bed_file))
  cat(sprintf("  Base covariates: %s\n", base_cov_file))
  cat(sprintf("  PEER covariates: %s\n", peer_cov_file))

  expression_samples <- read_expression_samples(bed_file)
  base_cov_dt <- fread(base_cov_file)
  peer_cov_dt <- fread(peer_cov_file)
  cov_dt <- build_mesc_indiv_covariates(
    base_cov_dt = base_cov_dt,
    peer_cov_dt = peer_cov_dt,
    expression_samples = expression_samples,
    fam_ids = fam_ids
  )

  cat(sprintf("  Samples in expression BED: %d\n", length(expression_samples)))
  cat(sprintf("  Samples retained in covariate table: %d\n", nrow(cov_dt)))

  fwrite(cov_dt, out_file, sep = "\t", quote = FALSE, na = "NA")
  cat(sprintf("  Saved: %s\n", out_file))
}

dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)
fam_ids <- fread(args$fam, header = FALSE, select = 2)[[1]]
celltypes <- resolve_celltypes(args$celltype, args$all)

cat(sprintf("Output directory: %s\n", args$outdir))
cat(sprintf("FAM file: %s\n", args$fam))
cat(sprintf("Cell types to process: %s\n", paste(celltypes, collapse = ", ")))

for (ct in celltypes) {
  process_celltype(ct, fam_ids, args$outdir)
}

cat("\nDone.\n")
