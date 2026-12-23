#!/usr/bin/env Rscript
# 1_1_prepare_peak_matrix_for_mesc_indiv.R
# Purpose: convert normalized caQTL peak BED phenotypes into MESC-compatible
#          feature matrices for individual-level analysis.
# Input:
#   - 13_mesc/0_peak_bed/{celltype}.mesc_peak.bed.gz
#   - 6_pipeline_data/1_processed_data/covariates/{celltype}_covariates_peer2.txt
#   - study genotype FAM file
# Output:
#   - 13_mesc/1_peak_matrix/{celltype}.mesc_peak_matrix.tsv.gz
# Example:
#   Rscript 3_mesc_indiv/1_prepare_inputs/1_1_prepare_peak_matrix_for_mesc_indiv.R --celltype TAL
#   Rscript 3_mesc_indiv/1_prepare_inputs/1_1_prepare_peak_matrix_for_mesc_indiv.R --all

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

DEFAULT_PEAK_BED_DIR <- file.path(ROOT_RESULT_DIR, "0_peak_bed")
COVAR_DIR <- file.path(PIPELINE_DIR, "1_processed_data", "covariates")
DEFAULT_OUTDIR <- file.path(ROOT_RESULT_DIR, "1_peak_matrix")
DEFAULT_FAM <- file.path(mesc_path("MESC_GENOTYPE_DIR"), "4_Final_3/plink/3_final_QCed.fam")
ALL_CELLTYPES <- c("CNT_CD_PC", "DCT", "DTL_ATL", "EC", "IC", "Immune", "PEC", "PTS", "injPT", "Podocyte", "Stromal", "TAL")

parser <- arg_parser("Prepare caQTL peak matrices for individual-level MESC.")
parser <- add_argument(parser, "--celltype", help = "One cell type name. Ignored when --all is set.", default = NA_character_)
parser <- add_argument(parser, "--all", help = "Process all supported cell types.", flag = TRUE)
parser <- add_argument(parser, "--peak-bed-dir", help = "Input directory containing normalized peak BED files.", default = DEFAULT_PEAK_BED_DIR)
parser <- add_argument(parser, "--outdir", help = "Output directory for prepared peak matrices.", default = DEFAULT_OUTDIR)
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

process_celltype <- function(celltype, fam_ids, peak_bed_dir, outdir) {
  peak_bed_file <- file.path(peak_bed_dir, sprintf("%s.mesc_peak.bed.gz", celltype))
  covar_file <- file.path(COVAR_DIR, sprintf("%s_covariates_peer2.txt", celltype))
  out_file <- file.path(outdir, sprintf("%s.mesc_peak_matrix.tsv.gz", celltype))

  cat(sprintf("\nProcessing %s peak matrix ...\n", celltype))
  cat(sprintf("  Input peak BED: %s\n", peak_bed_file))

  peak_bed_dt <- fread(peak_bed_file, check.names = FALSE)
  mesc_peak <- format_caqtl_peak_bed_for_mesc_indiv(peak_bed_dt)
  matrix_samples <- setdiff(names(mesc_peak), c("GENE", "CHR", "TSS"))
  cov_samples <- fread(covar_file, select = "ID")[["ID"]]
  keep_samples <- matrix_samples[matrix_samples %in% cov_samples & matrix_samples %in% fam_ids]

  cat(sprintf("  Peaks after autosome filter: %d\n", nrow(mesc_peak)))
  cat(sprintf("  Samples in matrix: %d\n", length(matrix_samples)))
  cat(sprintf("  Samples retained after covariate/FAM intersection: %d\n", length(keep_samples)))

  if (length(keep_samples) == 0L) {
    stop(sprintf("No common samples retained for %s", celltype), call. = FALSE)
  }

  mesc_peak <- mesc_peak[, c("GENE", "CHR", "TSS", keep_samples), with = FALSE]
  fwrite(mesc_peak, out_file, sep = "\t", quote = FALSE, na = "NA")
  cat(sprintf("  Saved: %s\n", out_file))
}

dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)
fam_ids <- fread(args$fam, header = FALSE, select = 2)[[1]]
celltypes <- resolve_celltypes(args$celltype, args$all)

cat(sprintf("Output directory: %s\n", args$outdir))
cat(sprintf("Peak BED directory: %s\n", args$peak_bed_dir))
cat(sprintf("FAM file: %s\n", args$fam))
cat(sprintf("Cell types to process: %s\n", paste(celltypes, collapse = ", ")))

for (ct in celltypes) {
  process_celltype(ct, fam_ids, args$peak_bed_dir, args$outdir)
}

cat("\nDone.\n")
