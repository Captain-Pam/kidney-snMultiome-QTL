#!/usr/bin/env Rscript
# Purpose: shared helper functions for the caQTL-specific MESC preparation scripts.
# Input: sourced by downstream R scripts
# Output: helper functions in the calling environment
# Example:
#   source("${MESC_CODE_DIR}/caqtl/0_shared/mesc_prepare_utils.R")

suppressPackageStartupMessages({
  library(data.table)
})

parse_caqtl_peak_name <- function(peak_id) {
  peak_id <- as.character(peak_id)
  if (length(peak_id) != 1L || is.na(peak_id) || !nzchar(peak_id)) {
    stop("Peak name must be a single non-empty string", call. = FALSE)
  }
  if (!grepl("^chr[^:]+:[0-9]+-[0-9]+$", peak_id)) {
    stop(sprintf("Peak name does not match chr:start-end format: %s", peak_id), call. = FALSE)
  }

  chr_text <- sub(":.*$", "", peak_id)
  coord_text <- sub("^[^:]+:", "", peak_id)
  start_bp <- as.integer(sub("-.*$", "", coord_text))
  end_bp <- as.integer(sub("^.*-", "", coord_text))
  chr_num <- suppressWarnings(as.integer(sub("^chr", "", chr_text)))

  if (is.na(start_bp) || is.na(end_bp) || end_bp < start_bp) {
    stop(sprintf("Invalid peak coordinates in %s", peak_id), call. = FALSE)
  }

  list(
    PEAK = peak_id,
    CHR = chr_num,
    START = start_bp,
    END = end_bp,
    # start_bp + 1, not start_bp. A peak named chr1:794848-795349 carries the
    # 0-based half-open BED interval, so its 1-based inclusive span is
    # 794849..795349 and the midpoint is floor((start_bp + 1 + end_bp) / 2).
    # MESC reads this column as a one-based position.
    ANCHOR = as.integer(floor((start_bp + 1 + end_bp) / 2))
  )
}

format_caqtl_peak_matrix_for_mesc_indiv <- function(peak_matrix_dt) {
  dt <- as.data.table(copy(peak_matrix_dt))
  if (ncol(dt) < 2L) {
    stop("Peak matrix must contain one feature column plus at least one sample column", call. = FALSE)
  }

  feature_col <- names(dt)[1]
  peak_ids <- as.character(dt[[feature_col]])
  if (any(is.na(peak_ids) | !nzchar(peak_ids))) {
    stop("Peak matrix contains empty peak IDs", call. = FALSE)
  }

  chr_text <- sub(":.*$", "", peak_ids)
  coord_text <- sub("^[^:]+:", "", peak_ids)
  start_bp <- suppressWarnings(as.integer(sub("-.*$", "", coord_text)))
  end_bp <- suppressWarnings(as.integer(sub("^.*-", "", coord_text)))
  chr_num <- suppressWarnings(as.integer(sub("^chr", "", chr_text)))
  anchor_bp <- as.integer(floor((start_bp + 1 + end_bp) / 2))

  malformed <- which(
    !grepl("^chr[^:]+:[0-9]+-[0-9]+$", peak_ids) |
      is.na(start_bp) | is.na(end_bp) | end_bp < start_bp
  )
  if (length(malformed) > 0L) {
    stop(sprintf(
      "Peak matrix contains malformed peak names, first bad example: %s",
      peak_ids[malformed[1]]
    ), call. = FALSE)
  }

  dt[, GENE := peak_ids]
  dt[, CHR := chr_num]
  dt[, TSS := anchor_bp]
  dt <- dt[CHR %in% 1:22 & !is.na(TSS)]

  sample_cols <- setdiff(names(dt), c(feature_col, "GENE", "CHR", "TSS"))
  out <- dt[, c("GENE", "CHR", "TSS", sample_cols), with = FALSE]
  out[]
}

format_caqtl_peak_bed_for_mesc_indiv <- function(peak_bed_dt) {
  dt <- as.data.table(copy(peak_bed_dt))
  required_cols <- c("#chr", "start", "end", "gene_id")
  missing_cols <- setdiff(required_cols, names(dt))
  if (length(missing_cols) > 0L) {
    stop(
      sprintf("Peak BED is missing required columns: %s", paste(missing_cols, collapse = ", ")),
      call. = FALSE
    )
  }

  peak_ids <- as.character(dt[["gene_id"]])
  if (any(is.na(peak_ids) | !nzchar(peak_ids))) {
    stop("Peak BED contains empty peak IDs", call. = FALSE)
  }

  parsed <- lapply(peak_ids, parse_caqtl_peak_name)
  chr_num <- vapply(parsed, function(x) x$CHR, integer(1))
  anchor_bp <- vapply(parsed, function(x) x$ANCHOR, integer(1))

  dt[, GENE := peak_ids]
  dt[, CHR := chr_num]
  dt[, TSS := anchor_bp]
  dt <- dt[CHR %in% 1:22 & !is.na(TSS)]

  sample_cols <- setdiff(names(dt), c(required_cols, "GENE", "CHR", "TSS"))
  out <- dt[, c("GENE", "CHR", "TSS", sample_cols), with = FALSE]
  out[]
}

build_caqtl_mesc_covariates <- function(cov_dt,
                                        expression_samples,
                                        fam_ids,
                                        sample_col = "ID") {
  dt <- as.data.table(copy(cov_dt))
  if (!sample_col %in% names(dt)) {
    stop(sprintf("Sample column %s not found in covariate table", sample_col), call. = FALSE)
  }

  dt[, sample_id := as.character(get(sample_col))]
  dt <- dt[!is.na(sample_id) & nzchar(sample_id)]
  dt <- dt[sample_id %in% expression_samples & sample_id %in% fam_ids]
  dt[, sample_order := match(sample_id, expression_samples)]
  dt <- dt[!is.na(sample_order)]
  setorder(dt, sample_order)

  dt[, `:=`(FID = sample_id, IID = sample_id)]
  drop_cols <- unique(c(sample_col, "sample_id", "sample_order"))
  keep_cols <- setdiff(names(dt), drop_cols)
  setcolorder(dt, c("FID", "IID", setdiff(keep_cols, c("FID", "IID"))))
  dt[, (drop_cols[drop_cols %in% names(dt)]) := NULL]
  dt[]
}
