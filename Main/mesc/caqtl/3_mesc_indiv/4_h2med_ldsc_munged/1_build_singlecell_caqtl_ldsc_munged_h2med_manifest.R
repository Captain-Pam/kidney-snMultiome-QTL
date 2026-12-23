#!/usr/bin/env Rscript

# Purpose: build a manifest for rerunning single-cell caQTL MESC h2med with
# LDSC-munged GWAS summary statistics.
# Input:
#   - fixed cell type list:
#     3_mesc_indiv/0_config/celltypes.txt
#   - existing single-cell caQTL per-celltype and joint expscore outputs
#   - the LDSC-munged GWAS files listed in 0_config/traits.tsv
# Output:
#   - 13_mesc/5_h2med_ldsc_munged/0_config/
#       singlecell_caqtl_ldsc_munged_h2med_manifest.tsv
# Example:
#   ${MESC_RSCRIPT} \
#     3_mesc_indiv/4_h2med_ldsc_munged/1_build_singlecell_caqtl_ldsc_munged_h2med_manifest.R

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

root_code_dir <- file.path(mesc_path("MESC_CODE_DIR"), "caqtl")
root_result_dir <- file.path(mesc_path("MESC_CAQTL_DIR"), "13_mesc")

celltype_path <- file.path(root_code_dir, "3_mesc_indiv", "0_config", "celltypes.txt")
out_root <- file.path(root_result_dir, "5_h2med_ldsc_munged")
out_config_dir <- file.path(out_root, "0_config")
manifest_path <- file.path(out_config_dir, "singlecell_caqtl_ldsc_munged_h2med_manifest.tsv")

# One row per GWAS trait, read from 0_config/traits.tsv so the trait set is
# configuration rather than code. Columns: trait_order, trait_label, and
# gwas_sumstat, which is a path relative to MESC_LDSC_DIR.
traits_path <- file.path(root_code_dir, "3_mesc_indiv", "0_config", "traits.tsv")
if (!file.exists(traits_path)) {
  stop(sprintf("Trait table does not exist: %s", traits_path), call. = FALSE)
}
traits_dt <- fread(traits_path, colClasses = "character", showProgress = FALSE)
missing_trait_cols <- setdiff(c("trait_order", "trait_label", "gwas_sumstat"), names(traits_dt))
if (length(missing_trait_cols) > 0L) {
  stop(sprintf(
    "Trait table is missing columns: %s",
    paste(missing_trait_cols, collapse = ", ")
  ), call. = FALSE)
}
if (nrow(traits_dt) == 0L) {
  stop(sprintf("No traits listed in: %s", traits_path), call. = FALSE)
}
traits_dt[, trait_order := as.integer(trait_order)]
traits_dt[, gwas_sumstat := file.path(mesc_path("MESC_LDSC_DIR"), gwas_sumstat)]
setorder(traits_dt, trait_order)

read_celltypes <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Cell type file does not exist: %s", path), call. = FALSE)
  }
  celltypes <- readLines(path, warn = FALSE)
  celltypes <- celltypes[nzchar(celltypes)]
  if (length(celltypes) == 0L) {
    stop(sprintf("No cell types found in: %s", path), call. = FALSE)
  }
  celltypes
}

build_per_celltype_rows <- function(celltypes, traits) {
  rows <- vector("list", length(celltypes) * nrow(traits))
  idx <- 0L
  for (trait_idx in seq_len(nrow(traits))) {
    trait <- traits[trait_idx]
    for (celltype in celltypes) {
      idx <- idx + 1L
      out_dir <- file.path(out_root, "1_per_celltype", trait$trait_label, celltype)
      rows[[idx]] <- data.table(
        result_type = "per_celltype",
        panel_label = celltype,
        celltype = celltype,
        group_label = "",
        trait_order = trait$trait_order,
        trait_label = trait$trait_label,
        gwas_sumstat = trait$gwas_sumstat,
        exp_chr_prefix = file.path(
          root_result_dir,
          "3_expscore_indiv",
          "4_expscore_by_celltype",
          celltype,
          "@",
          sprintf("%s.@", celltype)
        ),
        out_dir = out_dir,
        out_prefix = file.path(out_dir, sprintf("%s.%s", trait$trait_label, celltype))
      )
    }
  }
  rbindlist(rows, use.names = TRUE)
}

build_joint_rows <- function(traits) {
  group_label <- "kidney_12celltypes"
  rows <- vector("list", nrow(traits))
  for (trait_idx in seq_len(nrow(traits))) {
    trait <- traits[trait_idx]
    out_dir <- file.path(out_root, "2_joint_12celltypes", trait$trait_label, group_label)
    rows[[trait_idx]] <- data.table(
      result_type = "joint_12celltypes",
      panel_label = group_label,
      celltype = "",
      group_label = group_label,
      trait_order = trait$trait_order,
      trait_label = trait$trait_label,
      gwas_sumstat = trait$gwas_sumstat,
      exp_chr_prefix = file.path(
        root_result_dir,
        "4_h2med",
        "3_joint_expscore_by_group",
        group_label,
        "@",
        sprintf("%s.@", group_label)
      ),
      out_dir = out_dir,
      out_prefix = file.path(out_dir, sprintf("%s.%s", trait$trait_label, group_label))
    )
  }
  rbindlist(rows, use.names = TRUE)
}

validate_manifest_inputs <- function(manifest_dt) {
  missing_gwas <- manifest_dt[!file.exists(gwas_sumstat)]
  if (nrow(missing_gwas) > 0L) {
    stop(sprintf(
      "Missing GWAS files:\n%s",
      paste(unique(missing_gwas$gwas_sumstat), collapse = "\n")
    ), call. = FALSE)
  }

  missing_expscore <- list()
  for (row_idx in seq_len(nrow(manifest_dt))) {
    prefix_template <- manifest_dt$exp_chr_prefix[[row_idx]]
    for (chr in 1:22) {
      chr_prefix <- gsub("@", as.character(chr), prefix_template, fixed = TRUE)
      expscore_file <- sprintf("%s.expscore.gz", chr_prefix)
      if (!file.exists(expscore_file)) {
        missing_expscore[[length(missing_expscore) + 1L]] <- data.table(
          h2med_run_id = row_idx,
          trait_label = manifest_dt$trait_label[[row_idx]],
          panel_label = manifest_dt$panel_label[[row_idx]],
          chr = chr,
          missing_file = expscore_file
        )
      }
    }
  }

  if (length(missing_expscore) > 0L) {
    missing_dt <- rbindlist(missing_expscore)
    stop(sprintf(
      "Missing expscore files, first examples:\n%s",
      paste(head(missing_dt$missing_file, 10), collapse = "\n")
    ), call. = FALSE)
  }
}

main <- function() {
  celltypes <- read_celltypes(celltype_path)
  manifest_dt <- rbindlist(
    list(
      build_per_celltype_rows(celltypes, traits_dt),
      build_joint_rows(traits_dt)
    ),
    use.names = TRUE
  )
  manifest_dt[, h2med_run_id := .I]
  setcolorder(manifest_dt, c(
    "h2med_run_id",
    "result_type",
    "panel_label",
    "celltype",
    "group_label",
    "trait_order",
    "trait_label",
    "gwas_sumstat",
    "exp_chr_prefix",
    "out_dir",
    "out_prefix"
  ))

  validate_manifest_inputs(manifest_dt)

  dir.create(out_config_dir, recursive = TRUE, showWarnings = FALSE)
  fwrite(manifest_dt, manifest_path, sep = "\t", quote = FALSE)

  cat(sprintf("Wrote manifest: %s\n", manifest_path))
  cat(sprintf("Rows: %d\n", nrow(manifest_dt)))
  cat(sprintf("Per-celltype rows: %d\n", manifest_dt[result_type == "per_celltype", .N]))
  cat(sprintf("Joint rows: %d\n", manifest_dt[result_type == "joint_12celltypes", .N]))
}

if (sys.nframe() == 0L) {
  main()
}
