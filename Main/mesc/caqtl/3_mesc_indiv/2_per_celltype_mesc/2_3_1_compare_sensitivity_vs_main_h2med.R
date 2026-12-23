#!/usr/bin/env Rscript
# Purpose: compare one sensitivity per-cell-type caQTL MESC summary table against
# the current main result table for a selected set of traits and cell types.
# Input:
#   - one main `h2med_only.tsv` file
#   - one sensitivity `h2med_only.tsv` file
# Output:
#   - one comparison table with main/sensitivity estimates and deltas
# Example:
#   ${MESC_RSCRIPT} \
#     3_mesc_indiv/2_per_celltype_mesc/2_3_1_compare_sensitivity_vs_main_h2med.R \
#     --traits trait_one,trait_two \
#     --celltypes CNT_CD_PC,DCT,PTS,TAL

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

build_parser <- function() {
  parser <- arg_parser("Compare stricter sensitivity caQTL h2med results against the current main result table.")
  parser <- add_argument(
    parser,
    "--main-h2med-only",
    default = file.path(mesc_path("MESC_CAQTL_DIR"), "13_mesc/4_h2med/5_summaries/2026-04-06_per_celltype_h2med_inventory.h2med_only.tsv"),
    help = "Main h2med_only summary table."
  )
  parser <- add_argument(
    parser,
    "--sensitivity-h2med-only",
    help = "Sensitivity h2med_only summary table.",
    default = NA_character_
  )
  parser <- add_argument(
    parser,
    "--traits",
    help = "Comma-separated trait labels to compare.",
    default = "trait_one,trait_two"
  )
  parser <- add_argument(
    parser,
    "--celltypes",
    help = "Comma-separated cell types to compare.",
    default = "CNT_CD_PC,DCT,PTS,TAL"
  )
  parser <- add_argument(
    parser,
    "--out-file",
    help = "Output comparison table path.",
    default = NA_character_
  )
  parser
}

split_csv <- function(x) {
  values <- trimws(strsplit(x, ",", fixed = TRUE)[[1]])
  values[nzchar(values)]
}

read_and_filter <- function(path, traits, celltypes) {
  dt <- fread(path)
  required_cols <- c("trait", "celltype", "Estimate", "SE(Estimate)", "Estimate_over_h2", "SE(Estimate_over_h2)")
  missing_cols <- setdiff(required_cols, names(dt))
  if (length(missing_cols) > 0L) {
    stop(sprintf("Missing required columns in %s: %s", path, paste(missing_cols, collapse = ", ")))
  }
  dt[trait %in% traits & celltype %in% celltypes]
}

main <- function() {
  args <- parse_args(build_parser())
  if (is.na(args$sensitivity_h2med_only) || !nzchar(args$sensitivity_h2med_only)) {
    stop("--sensitivity-h2med-only is required", call. = FALSE)
  }

  traits <- split_csv(args$traits)
  celltypes <- split_csv(args$celltypes)
  out_file <- args$out_file
  if (is.na(out_file) || !nzchar(out_file)) {
    out_file <- sub("\\.tsv$", ".compare_main_vs_sensitivity.tsv", args$sensitivity_h2med_only)
  }

  main_dt <- read_and_filter(args$main_h2med_only, traits, celltypes)
  sens_dt <- read_and_filter(args$sensitivity_h2med_only, traits, celltypes)

  setnames(main_dt,
           c("Estimate", "SE(Estimate)", "Estimate_over_h2", "SE(Estimate_over_h2)"),
           c("main_estimate", "main_se", "main_estimate_over_h2", "main_se_over_h2"))
  setnames(sens_dt,
           c("Estimate", "SE(Estimate)", "Estimate_over_h2", "SE(Estimate_over_h2)"),
           c("sensitivity_estimate", "sensitivity_se", "sensitivity_estimate_over_h2", "sensitivity_se_over_h2"))

  keep_cols_main <- c("trait", "celltype", "main_estimate", "main_se", "main_estimate_over_h2", "main_se_over_h2")
  keep_cols_sens <- c("trait", "celltype", "sensitivity_estimate", "sensitivity_se", "sensitivity_estimate_over_h2", "sensitivity_se_over_h2")
  compare_dt <- merge(
    main_dt[, ..keep_cols_main],
    sens_dt[, ..keep_cols_sens],
    by = c("trait", "celltype"),
    all = TRUE
  )

  compare_dt[, delta_estimate := sensitivity_estimate - main_estimate]
  compare_dt[, delta_estimate_over_h2 := sensitivity_estimate_over_h2 - main_estimate_over_h2]
  compare_dt[, delta_se_over_h2 := sensitivity_se_over_h2 - main_se_over_h2]
  setorder(compare_dt, trait, celltype)

  fwrite(compare_dt, out_file, sep = "\t")
  cat(sprintf("Wrote: %s\n", out_file))
}

main()
