#!/usr/bin/env Rscript
# Purpose: collect a complete caQTL h2med summary catalog under one directory by
# copying strict summary tables into the main summary directory and generating
# all-trait main-vs-strict comparison tables for both per-celltype and joint results.
# Input:
#   - a main summary directory that already contains main per-celltype/joint summary tables
#   - a strict summary directory that contains strict per-celltype/joint summary tables
# Output:
#   - copied strict summary tables under the chosen output directory
#   - one manifest of copied/original summary files
#   - one all-trait per-celltype main-vs-strict comparison table
#   - one all-trait joint main-vs-strict comparison table
# Example:
#   ${MESC_RSCRIPT} \
#     ${MESC_CODE_DIR}/caqtl/3_mesc_indiv/4_summaries/4_1_collect_complete_h2med_summary_tables.R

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
  parser <- arg_parser("Collect complete caQTL h2med summary tables under one directory.")
  parser <- add_argument(
    parser,
    "--main-summary-dir",
    default = file.path(mesc_path("MESC_CAQTL_DIR"), "13_mesc/4_h2med/5_summaries"),
    help = "Directory with main summary tables."
  )
  parser <- add_argument(
    parser,
    "--strict-summary-dir",
    default = file.path(mesc_path("MESC_CAQTL_DIR"), "13_mesc/9_sensitivity/strict_count10_cpm0.8/5_summaries"),
    help = "Directory with strict summary tables."
  )
  parser <- add_argument(
    parser,
    "--out-dir",
    default = file.path(mesc_path("MESC_CAQTL_DIR"), "13_mesc/4_h2med/5_summaries"),
    help = "Output directory that should hold the complete summary set."
  )
  parser <- add_argument(
    parser,
    "--prefix",
    default = "2026-04-06_complete_h2med_summary_catalog",
    help = "Prefix used for generated manifest and comparison tables."
  )
  parser
}

require_file <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Required file not found: %s", path))
  }
  normalizePath(path, winslash = "/", mustWork = TRUE)
}

copy_strict_tables <- function(strict_summary_dir, out_dir) {
  strict_files <- list.files(strict_summary_dir, pattern = "\\.tsv$", full.names = TRUE)
  strict_files <- sort(strict_files)
  copied <- lapply(strict_files, function(src) {
    dest <- file.path(out_dir, basename(src))
    if (normalizePath(dirname(src), winslash = "/", mustWork = TRUE) !=
        normalizePath(out_dir, winslash = "/", mustWork = FALSE)) {
      ok <- file.copy(src, dest, overwrite = TRUE)
      if (!isTRUE(ok)) {
        stop(sprintf("Failed to copy %s to %s", src, dest))
      }
    } else {
      dest <- src
    }
    data.table(source_path = normalizePath(src, winslash = "/", mustWork = TRUE),
               copied_path = normalizePath(dest, winslash = "/", mustWork = TRUE),
               file_name = basename(dest))
  })
  rbindlist(copied, use.names = TRUE, fill = TRUE)
}

build_percell_compare <- function(main_summary_dir, strict_summary_dir) {
  main_file <- require_file(file.path(main_summary_dir, "2026-04-06_per_celltype_h2med_inventory.h2med_only.tsv"))
  strict_file <- require_file(file.path(strict_summary_dir, "2026-04-06_strict_count10_cpm0.8.h2med_only.tsv"))

  main_dt <- fread(main_file)
  strict_dt <- fread(strict_file)

  setnames(main_dt,
           c("Estimate", "SE(Estimate)", "Estimate_over_h2", "SE(Estimate_over_h2)"),
           c("main_estimate", "main_se_estimate", "main_over_h2", "main_se_over_h2"))
  setnames(strict_dt,
           c("Estimate", "SE(Estimate)", "Estimate_over_h2", "SE(Estimate_over_h2)"),
           c("strict_estimate", "strict_se_estimate", "strict_over_h2", "strict_se_over_h2"))

  out <- merge(
    main_dt[, .(trait, celltype, Quantity, main_estimate, main_se_estimate, main_over_h2, main_se_over_h2)],
    strict_dt[, .(trait, celltype, Quantity, strict_estimate, strict_se_estimate, strict_over_h2, strict_se_over_h2)],
    by = c("trait", "celltype", "Quantity"),
    all = TRUE
  )
  out[, delta_over_h2 := strict_over_h2 - main_over_h2]
  out[, delta_estimate := strict_estimate - main_estimate]
  setorder(out, trait, celltype, Quantity)
  out[]
}

build_joint_compare <- function(main_summary_dir, strict_summary_dir) {
  main_file <- require_file(file.path(main_summary_dir, "2026-04-06_joint_h2med_inventory.h2med_only.tsv"))
  strict_file <- require_file(file.path(strict_summary_dir, "2026-04-06_strict_count10_cpm0.8_joint.h2med_only.tsv"))

  main_dt <- fread(main_file)
  strict_dt <- fread(strict_file)

  setnames(main_dt,
           c("Estimate", "SE(Estimate)", "Estimate_over_h2", "SE(Estimate_over_h2)"),
           c("main_estimate", "main_se_estimate", "main_over_h2", "main_se_over_h2"))
  setnames(strict_dt,
           c("Estimate", "SE(Estimate)", "Estimate_over_h2", "SE(Estimate_over_h2)"),
           c("strict_estimate", "strict_se_estimate", "strict_over_h2", "strict_se_over_h2"))

  out <- merge(
    main_dt[, .(trait, joint_group, Quantity, main_estimate, main_se_estimate, main_over_h2, main_se_over_h2)],
    strict_dt[, .(trait, joint_group, Quantity, strict_estimate, strict_se_estimate, strict_over_h2, strict_se_over_h2)],
    by = c("trait", "joint_group", "Quantity"),
    all = TRUE
  )
  out[, delta_over_h2 := strict_over_h2 - main_over_h2]
  out[, delta_estimate := strict_estimate - main_estimate]
  setorder(out, trait, joint_group, Quantity)
  out[]
}

build_manifest <- function(main_summary_dir, strict_copy_manifest) {
  main_files <- list.files(main_summary_dir, pattern = "\\.tsv$", full.names = TRUE)
  main_manifest <- data.table(
    source = "main_or_complete_dir",
    file_name = basename(main_files),
    path = normalizePath(main_files, winslash = "/", mustWork = TRUE)
  )
  strict_manifest <- copy(strict_copy_manifest)[, .(
    source = "strict_source_copy",
    file_name,
    path = copied_path
  )]
  unique(rbindlist(list(main_manifest, strict_manifest), use.names = TRUE, fill = TRUE))
}

main <- function() {
  parser <- build_parser()
  argv <- parse_args(parser)

  dir.create(argv$out_dir, recursive = TRUE, showWarnings = FALSE)

  strict_copy_manifest <- copy_strict_tables(argv$strict_summary_dir, argv$out_dir)
  per_compare <- build_percell_compare(argv$main_summary_dir, argv$strict_summary_dir)
  joint_compare <- build_joint_compare(argv$main_summary_dir, argv$strict_summary_dir)
  manifest <- build_manifest(argv$out_dir, strict_copy_manifest)

  manifest_file <- file.path(argv$out_dir, sprintf("%s.manifest.tsv", argv$prefix))
  per_compare_file <- file.path(argv$out_dir, sprintf("%s.percell_main_vs_strict.tsv", argv$prefix))
  joint_compare_file <- file.path(argv$out_dir, sprintf("%s.joint_main_vs_strict.tsv", argv$prefix))

  fwrite(manifest, manifest_file, sep = "\t")
  fwrite(per_compare, per_compare_file, sep = "\t")
  fwrite(joint_compare, joint_compare_file, sep = "\t")

  cat(sprintf("Copied %d strict summary tables into %s\n", nrow(strict_copy_manifest), argv$out_dir))
  cat(sprintf("Wrote: %s\n", manifest_file))
  cat(sprintf("Wrote: %s\n", per_compare_file))
  cat(sprintf("Wrote: %s\n", joint_compare_file))
}

main()
