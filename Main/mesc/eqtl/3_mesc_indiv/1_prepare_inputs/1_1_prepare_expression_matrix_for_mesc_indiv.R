#!/usr/bin/env Rscript
# 1_1_prepare_expression_matrix_for_mesc_indiv.R
# Purpose: convert finalized expression BED files into MESC individual-level
#          expression matrices.
# Input:
#   - 4_bed/{celltype}.expression.bed.gz
#   - 3_final_QCed.fam
# Output:
#   - 13_mesc/1_expression_matrix/{celltype}.mesc_expression.tsv.gz
# Example:
#   Rscript 3_mesc_indiv/1_prepare_inputs/1_1_prepare_expression_matrix_for_mesc_indiv.R --celltype TAL
#   Rscript 3_mesc_indiv/1_prepare_inputs/1_1_prepare_expression_matrix_for_mesc_indiv.R --all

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
DEFAULT_OUTDIR <- file.path(ROOT_RESULT_DIR, "1_expression_matrix")
DEFAULT_FAM <- file.path(mesc_path("MESC_GENOTYPE_DIR"), "4_Final_3/plink/3_final_QCed.fam")
ALL_CELLTYPES <- c("CNT_CD_PC", "DCT", "DTL_ATL", "EC", "IC", "Immune", "PEC", "PTS", "injPT", "Podocyte", "Stromal", "TAL")

parser <- arg_parser("Prepare MESC individual-level expression matrices from finalized BED files.")
parser <- add_argument(parser, "--celltype", help = "One cell type name. Ignored when --all is set.", default = NA_character_)
parser <- add_argument(parser, "--all", help = "Process all supported cell types.", flag = TRUE)
parser <- add_argument(parser, "--outdir", help = "Output directory for prepared matrices.", default = DEFAULT_OUTDIR)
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

process_celltype <- function(celltype, bed_dir, fam_ids, outdir) {
  bed_file <- file.path(bed_dir, sprintf("%s.expression.bed.gz", celltype))
  out_file <- file.path(outdir, sprintf("%s.mesc_expression.tsv.gz", celltype))

  cat(sprintf("\nProcessing %s expression matrix ...\n", celltype))
  cat(sprintf("  Input BED: %s\n", bed_file))

  bed_dt <- fread(bed_file)
  mesc_expr <- format_expression_bed_for_mesc_indiv(bed_dt)
  sample_cols <- setdiff(names(mesc_expr), c("GENE", "CHR", "TSS"))
  kept_samples <- sample_cols[sample_cols %in% fam_ids]

  cat(sprintf("  Genes after autosome filter: %d\n", nrow(mesc_expr)))
  cat(sprintf("  Samples in BED: %d\n", length(sample_cols)))
  cat(sprintf("  Samples retained in FAM: %d\n", length(kept_samples)))

  mesc_expr <- mesc_expr[, c("GENE", "CHR", "TSS", kept_samples), with = FALSE]
  fwrite(mesc_expr, out_file, sep = "\t", quote = FALSE, na = "NA")
  cat(sprintf("  Saved: %s\n", out_file))
}

dir.create(args$outdir, showWarnings = FALSE, recursive = TRUE)
fam_ids <- fread(args$fam, header = FALSE, select = 2)[[1]]
celltypes <- resolve_celltypes(args$celltype, args$all)

cat(sprintf("Output directory: %s\n", args$outdir))
cat(sprintf("FAM file: %s\n", args$fam))
cat(sprintf("Cell types to process: %s\n", paste(celltypes, collapse = ", ")))

for (ct in celltypes) {
  process_celltype(ct, BED_DIR, fam_ids, args$outdir)
}

cat("\nDone.\n")
