#!/usr/bin/env Rscript

# Purpose:
#   Merge partitioned h2 outputs across annotation types by extracting
#   the custom annotation row from each .results file.
#
# Inputs:
#   --manifest    Manifest TSV with h2_out_prefix and metadata
#   --out_file    Output gzipped TSV for custom-row summary
#   --expect_n    Expected number of jobs/rows
#
# Outputs:
#   <out_file> with one row per job (custom annotation only), including:
#   - within-file FDR (Enrichment_fdr_within_file)
#   - global FDR across all extracted rows (Enrichment_fdr_global)
#   - LDSC coefficient/tau P value (P), computed from the coefficient
#     z-score when the LDSC output does not include a P column
#
# Rscript \
#     Main/sldsc/h2/3_collect_custom_rows.R \
#     --manifest data/sldsc/h2/baselineLD_v2.2/manifest/h2_jobs.tsv \
#     --out_file data/sldsc/h2/baselineLD_v2.2/summary/h2_custom_rows.tsv.gz \
#     --expect_n 1152

# Rscript \
#     Main/sldsc/h2/3_collect_custom_rows.R \
#     --manifest data/sldsc/h2/baseline_v1.2/manifest/h2_jobs.tsv \
#     --out_file data/sldsc/h2/baseline_v1.2/summary/h2_custom_rows.tsv.gz \
#     --expect_n 1152


suppressPackageStartupMessages({
  library(argparser)
  library(data.table)
})

get_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE))
  }
  ofile <- sys.frames()[[1]]$ofile
  if (!is.null(ofile)) {
    return(normalizePath(ofile, winslash = "/", mustWork = FALSE))
  }
  normalizePath(".", winslash = "/", mustWork = FALSE)
}

write_tsv_gz <- function(dt, out_file) {
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  con <- gzfile(out_file, open = "wt")
  on.exit(close(con), add = TRUE)
  write.table(dt, file = con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

script_path <- get_script_path()
script_dir <- dirname(script_path)
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = FALSE)

p <- arg_parser("Merge custom annotation rows from LDSC partitioned h2 results")
p <- add_argument(
  p, "--manifest",
  type = "character",
  default = "",
  help = "Input manifest TSV."
)
p <- add_argument(
  p, "--out_file",
  type = "character",
  default = "data/sldsc/h2/summary/h2_custom_rows.tsv.gz",
  help = "Output gzipped TSV."
)
p <- add_argument(
  p, "--expect_n",
  type = "integer",
  default = NA_integer_,
  help = "Expected number of extracted rows."
)
args <- parse_args(p)

if (!nzchar(args$manifest) || !file.exists(args$manifest)) {
  stop(sprintf("Manifest not found: %s", args$manifest))
}

manifest <- fread(args$manifest)
required_manifest_cols <- c(
  "job_id", "build", "window", "annotation_type", "cell_type", "h2_out_prefix"
)
missing_manifest_cols <- setdiff(required_manifest_cols, names(manifest))
if (length(missing_manifest_cols) > 0) {
  stop(sprintf("Manifest missing columns: %s", paste(missing_manifest_cols, collapse = ",")))
}

rows <- vector("list", nrow(manifest))
metadata_cols <- c("job_id", intersect("trait_id", names(manifest)), "build", "window", "annotation_type", "cell_type")

for (i in seq_len(nrow(manifest))) {
  m <- manifest[i]
  results_file <- paste0(m$h2_out_prefix, ".results")
  if (!file.exists(results_file)) {
    stop(sprintf("Missing results file for job_id=%s: %s", m$job_id, results_file))
  }

  dt <- fread(results_file)
  required_result_cols <- c(
    "Category", "Prop._SNPs", "Prop._h2", "Prop._h2_std_error",
    "Enrichment", "Enrichment_std_error", "Enrichment_p",
    "Coefficient", "Coefficient_std_error", "Coefficient_z-score"
  )
  missing_result_cols <- setdiff(required_result_cols, names(dt))
  if (length(missing_result_cols) > 0) {
    stop(sprintf(
      "Results file missing columns for job_id=%s: %s",
      m$job_id,
      paste(missing_result_cols, collapse = ",")
    ))
  }

  if (!"P" %in% names(dt)) {
    dt[, P := 2 * pnorm(-abs(as.numeric(`Coefficient_z-score`)))]
  } else {
    dt[, P := suppressWarnings(as.numeric(P))]
  }

  dt[, Enrichment_fdr_within_file := p.adjust(Enrichment_p, method = "fdr")]

  custom_name <- if ("custom_name" %in% names(manifest)) m$custom_name else m$cell_type
  target_category <- paste0(custom_name, "L2_0")
  hit <- dt[Category == target_category]
  if (nrow(hit) != 1) {
    stop(sprintf(
      "Expected exactly one custom row for job_id=%s, category=%s, found=%d",
      m$job_id, target_category, nrow(hit)
    ))
  }

  out_row <- cbind(
    m[, ..metadata_cols],
    hit[, .(
      Category,
      Prop._SNPs,
      Prop._h2,
      Prop._h2_std_error,
      Enrichment,
      Enrichment_std_error,
      Enrichment_p,
      Enrichment_fdr_within_file,
      Coefficient,
      Coefficient_std_error,
      `Coefficient_z-score`,
      P
    )]
  )
  out_row[, custom_category_expected := target_category]
  out_row[, results_file := results_file]
  rows[[i]] <- out_row
}

merged <- rbindlist(rows, use.names = TRUE, fill = TRUE)

if (!is.na(args$expect_n) && nrow(merged) != args$expect_n) {
  stop(sprintf("Extracted row count mismatch: expected=%d actual=%d", args$expect_n, nrow(merged)))
}

merged[, Enrichment_fdr_global := p.adjust(Enrichment_p, method = "fdr")]
setorder(merged, annotation_type, cell_type)

write_tsv_gz(merged, args$out_file)
cat(sprintf("Wrote %d rows to %s\n", nrow(merged), args$out_file))
