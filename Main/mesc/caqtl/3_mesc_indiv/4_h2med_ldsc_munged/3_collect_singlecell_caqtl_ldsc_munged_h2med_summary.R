#!/usr/bin/env Rscript

# Purpose: collect LDSC-munged single-cell caQTL MESC h2med results into
# summary tables for downstream comparison with bulk and single-cell QTL panels.
# Input:
#   - 13_mesc/5_h2med_ldsc_munged/0_config/
#       singlecell_caqtl_ldsc_munged_h2med_manifest.tsv
#   - per-task `.all.h2med` outputs from step 2
# Output:
#   - 13_mesc/5_h2med_ldsc_munged/3_summaries/
#       singlecell_caqtl_ldsc_munged_h2med.all_results.tsv
#       singlecell_caqtl_ldsc_munged_h2med.key_traits.tsv
# Example:
#   ${MESC_RSCRIPT} \
#     3_mesc_indiv/4_h2med_ldsc_munged/3_collect_singlecell_caqtl_ldsc_munged_h2med_summary.R

# Paths come from the environment; see config.sh for the full list and defaults.
mesc_path <- function(name) {
  value <- Sys.getenv(name, unset = "")
  if (!nzchar(value)) {
    stop(sprintf("%s is not set. Source config.sh, or set it yourself.", name), call. = FALSE)
  }
  value
}
suppressPackageStartupMessages({
  library(data.table)
})

root_result_dir <- file.path(mesc_path("MESC_CAQTL_DIR"), "13_mesc")
result_root <- file.path(root_result_dir, "5_h2med_ldsc_munged")
manifest_path <- file.path(result_root, "0_config", "singlecell_caqtl_ldsc_munged_h2med_manifest.tsv")
summary_dir <- file.path(result_root, "3_summaries")
all_summary_path <- file.path(summary_dir, "singlecell_caqtl_ldsc_munged_h2med.all_results.tsv")
key_summary_path <- file.path(summary_dir, "singlecell_caqtl_ldsc_munged_h2med.key_traits.tsv")

read_all_h2med <- function(path) {
  if (!file.exists(path)) {
    return(data.table(
      status = "missing",
      h2med = NA_real_,
      h2med_se = NA_real_,
      h2med_over_h2 = NA_real_,
      h2med_over_h2_se = NA_real_,
      h2 = NA_real_,
      h2_se = NA_real_
    ))
  }

  dt <- fread(path)
  if (ncol(dt) < 5L || !"Quantity" %in% names(dt)) {
    return(data.table(
      status = "malformed",
      h2med = NA_real_,
      h2med_se = NA_real_,
      h2med_over_h2 = NA_real_,
      h2med_over_h2_se = NA_real_,
      h2 = NA_real_,
      h2_se = NA_real_
    ))
  }

  h2med_row <- dt[Quantity == "h2med"]
  h2_row <- dt[Quantity == "h2"]
  if (nrow(h2med_row) != 1L || nrow(h2_row) != 1L) {
    return(data.table(
      status = "missing_quantity",
      h2med = NA_real_,
      h2med_se = NA_real_,
      h2med_over_h2 = NA_real_,
      h2med_over_h2_se = NA_real_,
      h2 = NA_real_,
      h2_se = NA_real_
    ))
  }

  data.table(
    status = "ok",
    h2med = as.numeric(h2med_row[[2]]),
    h2med_se = as.numeric(h2med_row[[3]]),
    h2med_over_h2 = as.numeric(h2med_row[[4]]),
    h2med_over_h2_se = as.numeric(h2med_row[[5]]),
    h2 = as.numeric(h2_row[[2]]),
    h2_se = as.numeric(h2_row[[3]])
  )
}

main <- function() {
  if (!file.exists(manifest_path)) {
    stop(sprintf("Manifest does not exist: %s", manifest_path), call. = FALSE)
  }
  manifest_dt <- fread(manifest_path)

  summary_list <- vector("list", nrow(manifest_dt))
  for (idx in seq_len(nrow(manifest_dt))) {
    row_dt <- manifest_dt[idx]
    all_path <- sprintf("%s.all.h2med", row_dt$out_prefix)
    categories_path <- sprintf("%s.categories.h2med", row_dt$out_prefix)
    log_path <- sprintf("%s.log", row_dt$out_prefix)
    metrics_dt <- read_all_h2med(all_path)

    summary_list[[idx]] <- cbind(
      row_dt[, .(
        h2med_run_id,
        result_type,
        panel_label,
        celltype,
        group_label,
        trait_order,
        trait_label,
        gwas_sumstat
      )],
      metrics_dt,
      data.table(
        all_h2med_path = all_path,
        categories_h2med_path = categories_path,
        log_path = log_path
      )
    )
  }

  summary_dt <- rbindlist(summary_list, use.names = TRUE, fill = TRUE)
  setorder(summary_dt, trait_order, result_type, panel_label)

  dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
  fwrite(summary_dt, all_summary_path, sep = "\t", quote = FALSE)

  key_dt <- summary_dt[status == "ok"]
  key_dt[, h2med_over_h2_percent := 100 * h2med_over_h2]
  key_dt[, rank_h2med_over_h2 := frank(-h2med_over_h2, ties.method = "min"), by = trait_label]
  setorder(key_dt, trait_order, rank_h2med_over_h2, result_type, panel_label)
  fwrite(key_dt, key_summary_path, sep = "\t", quote = FALSE)

  cat(sprintf("Wrote all summary: %s\n", all_summary_path))
  cat(sprintf("Wrote key summary: %s\n", key_summary_path))
  cat(sprintf("Rows: %d\n", nrow(summary_dt)))
  cat(sprintf("OK rows: %d\n", summary_dt[status == "ok", .N]))
  cat(sprintf("Non-OK rows: %d\n", summary_dt[status != "ok", .N]))

  if (summary_dt[status != "ok", .N] > 0L) {
    print(summary_dt[status != "ok", .(h2med_run_id, result_type, panel_label, trait_label, status, all_h2med_path)])
  }
}

if (sys.nframe() == 0L) {
  main()
}
