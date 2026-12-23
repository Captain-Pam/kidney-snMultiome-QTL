#!/usr/bin/env Rscript
# 1_2_prepare_covariates_for_mesc_indiv.R
# Purpose: convert processed caQTL peer2 covariate tables into MESC/GCTA-compatible
#          covariate files ordered to match the prepared peak matrices.
# Input:
#   - 6_pipeline_data/1_processed_data/covariates/{celltype}_covariates_peer2.txt
#   - 13_mesc/1_peak_matrix/{celltype}.mesc_peak_matrix.tsv.gz
#   - study genotype FAM file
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

ROOT_CODE_DIR <- file.path(mesc_path("MESC_CODE_DIR"), "caqtl")
ROOT_RESULT_DIR <- file.path(mesc_path("MESC_CAQTL_DIR"), "13_mesc")
PIPELINE_DIR <- file.path(mesc_path("MESC_CAQTL_DIR"), "6_pipeline_data")
source(file.path(ROOT_CODE_DIR, "0_shared", "mesc_prepare_utils.R"))

COVAR_DIR <- file.path(PIPELINE_DIR, "1_processed_data", "covariates")
PEAK_MATRIX_DIR <- file.path(ROOT_RESULT_DIR, "1_peak_matrix")
DEFAULT_OUTDIR <- file.path(ROOT_RESULT_DIR, "2_covariates")
DEFAULT_FAM <- file.path(mesc_path("MESC_GENOTYPE_DIR"), "4_Final_3/plink/3_final_QCed.fam")
ALL_CELLTYPES <- c("CNT_CD_PC", "DCT", "DTL_ATL", "EC", "IC", "Immune", "PEC", "PTS", "injPT", "Podocyte", "Stromal", "TAL")

parser <- arg_parser("Prepare caQTL MESC/GCTA-compatible covariate tables from peer2 covariates.")
parser <- add_argument(parser, "--celltype", help = "One cell type name. Ignored when --all is set.", default = NA_character_)
parser <- add_argument(parser, "--all", help = "Process all supported cell types.", flag = TRUE)
parser <- add_argument(parser, "--outdir", help = "Output directory for prepared covariate files.", default = DEFAULT_OUTDIR)
parser <- add_argument(parser, "--fam", help = "FAM file used to keep genotype-matched samples.", default = DEFAULT_FAM)
args <- parse_args(parser)

resolve_celltypes <- function(celltype_arg, run_all) {
  if (isTRUE(run_all)) return(ALL_CELLTYPES)
  if (is.na(celltype_arg) || !nzchar(celltype_arg)) {
    stop("Please provide --celltype or set --all", call. = FALSE)
  }
  if (!celltype_arg %in% ALL_CELLTYPES) {
    stop(sprintf("Unsupported cell type: %s", celltype_arg), call. = FALSE)
  }
  celltype_arg
}

read_matrix_samples <- function(matrix_file) {
  con <- gzfile(matrix_file, open = "rt")
  on.exit(close(con), add = TRUE)
  header <- readLines(con, n = 1L)
  strsplit(header, "\t", fixed = TRUE)[[1]][-(1:3)]
}

process_celltype <- function(celltype, fam_ids, outdir) {
  covar_file <- file.path(COVAR_DIR, sprintf("%s_covariates_peer2.txt", celltype))
  peak_matrix_file <- file.path(PEAK_MATRIX_DIR, sprintf("%s.mesc_peak_matrix.tsv.gz", celltype))
  out_file <- file.path(outdir, sprintf("%s.mesc_covariates.txt", celltype))

  cat(sprintf("\nProcessing %s covariates ...\n", celltype))
  cat(sprintf("  Input covariates: %s\n", covar_file))
  cat(sprintf("  Peak matrix: %s\n", peak_matrix_file))

  expression_samples <- read_matrix_samples(peak_matrix_file)
  cov_dt <- fread(covar_file)
  mesc_cov <- build_caqtl_mesc_covariates(
    cov_dt = cov_dt,
    expression_samples = expression_samples,
    fam_ids = fam_ids,
    sample_col = "ID"
  )

  cat(sprintf("  Samples in prepared peak matrix: %d\n", length(expression_samples)))
  cat(sprintf("  Samples retained in covariate table: %d\n", nrow(mesc_cov)))

  fwrite(mesc_cov, out_file, sep = "\t", quote = FALSE, na = "NA")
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
