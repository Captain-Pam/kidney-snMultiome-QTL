#!/usr/bin/env Rscript
# Purpose: summarize all finished joint caQTL MESC `all.h2med` results into one
# long table plus compact `h2med / h2` summaries across traits and joint groups.
# Input:
#   - a root directory that stores joint MESC results under
#     `4_h2med_joint_groups/{trait}/{group}/{trait}.{group}.all.h2med`
# Output:
#   - one long-form table with all collected quantities
#   - one `h2med`-only table
#   - one trait x joint-group matrix of `Estimate_over_h2`
# Example:
#   ${MESC_RSCRIPT} \
#     ${MESC_CODE_DIR}/caqtl/3_mesc_indiv/3_joint_mesc/3_3_summarize_joint_h2med_results.R \
#     --h2med-root ${MESC_CAQTL_DIR}/13_mesc/9_sensitivity/strict_count10_cpm0.8/4_h2med/4_h2med_joint_groups \
#     --out-dir ${MESC_CAQTL_DIR}/13_mesc/9_sensitivity/strict_count10_cpm0.8/5_summaries \
#     --prefix 2026-04-06_strict_count10_cpm0.8_joint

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
  parser <- arg_parser("Summarize joint caQTL MESC h2med results across traits.")
  parser <- add_argument(
    parser,
    "--h2med-root",
    default = file.path(mesc_path("MESC_CAQTL_DIR"), "13_mesc/4_h2med/4_h2med_joint_groups"),
    help = "Root directory that stores trait-level joint h2med results."
  )
  parser <- add_argument(
    parser,
    "--out-dir",
    default = file.path(mesc_path("MESC_CAQTL_DIR"), "13_mesc/4_h2med/5_summaries"),
    help = "Directory for summary output tables."
  )
  parser <- add_argument(
    parser,
    "--prefix",
    default = "2026-04-06_joint_h2med_inventory",
    help = "Prefix used for all written summary files."
  )
  parser
}

get_trait_dirs <- function(h2med_root) {
  dirs <- list.dirs(h2med_root, full.names = TRUE, recursive = FALSE)
  dirs[file.info(dirs)$isdir]
}

read_all_h2med_file <- function(all_h2med_file, trait_label, group_label) {
  dt <- fread(all_h2med_file)
  required_cols <- c("Quantity", "Estimate", "SE(Estimate)", "Estimate_over_h2", "SE(Estimate_over_h2)")
  missing_cols <- setdiff(required_cols, names(dt))
  if (length(missing_cols) > 0L) {
    stop(sprintf(
      "Missing required columns in %s: %s",
      all_h2med_file,
      paste(missing_cols, collapse = ", ")
    ))
  }
  dt[, trait := trait_label]
  dt[, joint_group := group_label]
  dt[]
}

summarize_trait_dir <- function(trait_dir) {
  trait_label <- basename(trait_dir)
  group_dirs <- list.dirs(trait_dir, full.names = TRUE, recursive = FALSE)
  group_dirs <- group_dirs[file.info(group_dirs)$isdir]
  if (length(group_dirs) == 0L) {
    return(NULL)
  }

  rbindlist(lapply(group_dirs, function(group_dir) {
    group_label <- basename(group_dir)
    all_h2med_file <- file.path(group_dir, sprintf("%s.%s.all.h2med", trait_label, group_label))
    if (!file.exists(all_h2med_file)) {
      stop(sprintf("Missing all.h2med file: %s", all_h2med_file))
    }
    read_all_h2med_file(all_h2med_file, trait_label = trait_label, group_label = group_label)
  }), use.names = TRUE, fill = TRUE)
}

main <- function() {
  parser <- build_parser()
  argv <- parse_args(parser)

  dir.create(argv$out_dir, recursive = TRUE, showWarnings = FALSE)

  trait_dirs <- get_trait_dirs(argv$h2med_root)
  if (length(trait_dirs) == 0L) {
    stop(sprintf("No trait directories found under %s", argv$h2med_root))
  }

  long_dt <- rbindlist(lapply(trait_dirs, summarize_trait_dir), use.names = TRUE, fill = TRUE)
  if (nrow(long_dt) == 0L) {
    stop("No joint h2med records were collected.")
  }

  setcolorder(long_dt, c(
    "trait", "joint_group", "Quantity", "Estimate", "SE(Estimate)",
    "Estimate_over_h2", "SE(Estimate_over_h2)"
  ))
  setorder(long_dt, trait, joint_group, Quantity)

  h2med_dt <- copy(long_dt[Quantity == "h2med"])
  setorder(h2med_dt, -Estimate_over_h2, trait, joint_group)

  h2med_matrix_dt <- dcast(
    h2med_dt,
    trait ~ joint_group,
    value.var = "Estimate_over_h2"
  )

  fwrite(long_dt, file.path(argv$out_dir, sprintf("%s.long.tsv", argv$prefix)), sep = "\t")
  fwrite(h2med_dt, file.path(argv$out_dir, sprintf("%s.h2med_only.tsv", argv$prefix)), sep = "\t")
  fwrite(h2med_matrix_dt, file.path(argv$out_dir, sprintf("%s.h2med_over_h2_matrix.tsv", argv$prefix)), sep = "\t")

  cat(sprintf("Collected %d rows across %d traits and %d joint groups\n",
              nrow(long_dt), uniqueN(long_dt$trait), uniqueN(long_dt$joint_group)))
  cat(sprintf("Wrote: %s\n", file.path(argv$out_dir, sprintf("%s.long.tsv", argv$prefix))))
  cat(sprintf("Wrote: %s\n", file.path(argv$out_dir, sprintf("%s.h2med_only.tsv", argv$prefix))))
  cat(sprintf("Wrote: %s\n", file.path(argv$out_dir, sprintf("%s.h2med_over_h2_matrix.tsv", argv$prefix))))
}

main()
