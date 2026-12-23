#!/usr/bin/env Rscript

# Purpose:
#   Merge one custom LD score prefix with a baseline LDSC model into one
#   merged LD score prefix (per chromosome files: .annot.gz,
#   .l2.ldscore.gz, .l2.M, .l2.M_5_50).
#
# Inputs:
#   --custom_prefix   Custom LD score prefix (without .chr suffix)
#   --merged_prefix   Output merged LD score prefix
#   --custom_name     Annotation column name in merged files
#   --baseline_dir    Baseline LD score directory
#   --baseline_prefix Baseline file prefix before chromosome number
#   --chr_start       Start chromosome (default: 1)
#   --chr_end         End chromosome (default: 22)
#
# Outputs:
#   <merged_prefix>.<chr>.annot.gz
#   <merged_prefix>.<chr>.l2.ldscore.gz
#   <merged_prefix>.<chr>.l2.M
#   <merged_prefix>.<chr>.l2.M_5_50
#
# Example:
#   Rscript \
#     Main/sldsc/h2/1_merge_ldscores.R \
#     --custom_prefix data/sldsc/ldscores/custom/hg19/w0/o4g_linked_peaks/CNT_CD_PC/CNT_CD_PC \
#     --merged_prefix data/sldsc/ldscores/baselineLD_v2.2/hg19/w0/o4g_linked_peaks/CNT_CD_PC/CNT_CD_PC \
#     --custom_name CNT_CD_PC
#
#   Use hg19 baseline v1.2:
#     .../Rscript Main/sldsc/h2/1_merge_ldscores.R \
#       --custom_prefix data/sldsc/ldscores/custom/hg19/w0/o4g_linked_peaks/CNT_CD_PC/CNT_CD_PC \
#       --merged_prefix data/sldsc/ldscores/baseline_v1.2/hg19/w0/o4g_linked_peaks/CNT_CD_PC/CNT_CD_PC \
#       --custom_name CNT_CD_PC \
#       --baseline_dir data/reference/ldsc/1000G_Phase3_EUR_baseline_v1.2_ldscores \
#       --baseline_prefix baseline

suppressPackageStartupMessages({
  library(argparser)
  library(data.table)
})

req_file <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("Missing file: %s", path))
  }
}

assert_unique_keys <- function(dt, key_cols, label, chr) {
  dup_dt <- unique(dt[duplicated(dt, by = key_cols), ..key_cols])
  if (nrow(dup_dt) > 0L) {
    first_dup <- dup_dt[1]
    stop(sprintf(
      "%s has duplicated key rows at chr%d, first duplicate: CHR=%s SNP=%s BP=%s",
      label, chr, first_dup[[key_cols[1]]], first_dup[[key_cols[2]]], first_dup[[key_cols[3]]]
    ))
  }
}

assert_identical_ld_keys <- function(base_ld, custom_small, key_cols, chr) {
  if (nrow(base_ld) != nrow(custom_small)) {
    base_only <- fsetdiff(base_ld[, ..key_cols], custom_small[, ..key_cols])
    custom_only <- fsetdiff(custom_small[, ..key_cols], base_ld[, ..key_cols])
    stop(sprintf(
      paste0(
        "LD score key mismatch chr%d: baseline_rows=%d custom_rows=%d ",
        "baseline_only_n=%d custom_only_n=%d"
      ),
      chr, nrow(base_ld), nrow(custom_small), nrow(base_only), nrow(custom_only)
    ))
  }

  base_key <- base_ld[, ..key_cols]
  custom_key <- custom_small[, ..key_cols]
  identical_rows <- base_key$CHR == custom_key$CHR &
    base_key$SNP == custom_key$SNP &
    base_key$BP == custom_key$BP

  if (!all(identical_rows)) {
    first_bad <- which(!identical_rows)[1]
    base_only <- fsetdiff(base_key, custom_key)
    custom_only <- fsetdiff(custom_key, base_key)
    stop(sprintf(
      paste0(
        "LD score key mismatch chr%d at row %d: ",
        "baseline=(CHR=%s,SNP=%s,BP=%s) custom=(CHR=%s,SNP=%s,BP=%s); ",
        "baseline_only_n=%d custom_only_n=%d"
      ),
      chr,
      first_bad,
      base_key$CHR[first_bad], base_key$SNP[first_bad], base_key$BP[first_bad],
      custom_key$CHR[first_bad], custom_key$SNP[first_bad], custom_key$BP[first_bad],
      nrow(base_only), nrow(custom_only)
    ))
  }
}

p <- arg_parser("Merge one custom LD score prefix with a baseline LDSC model")
p <- add_argument(p, "--custom_prefix", type = "character", help = "Custom LD score prefix.")
p <- add_argument(p, "--merged_prefix", type = "character", help = "Merged output prefix.")
p <- add_argument(p, "--custom_name", type = "character", default = "", help = "Custom annotation name.")
p <- add_argument(
  p, "--baseline_dir",
  type = "character",
  default = Sys.getenv("LDSC_BASELINELD_DIR",
    "data/reference/ldsc/1000G_Phase3_EUR_baselineLD_v2.2_ldscores"),
  help = "Baseline LD score directory."
)
p <- add_argument(
  p, "--baseline_prefix",
  type = "character",
  default = "baselineLD",
  help = "Baseline file prefix before chromosome number, e.g. baselineLD or baseline."
)
p <- add_argument(p, "--chr_start", type = "integer", default = 1, help = "Start chromosome.")
p <- add_argument(p, "--chr_end", type = "integer", default = 22, help = "End chromosome.")
args <- parse_args(p)

if (is.null(args$custom_prefix) || !nzchar(args$custom_prefix)) stop("--custom_prefix is required.")
if (is.null(args$merged_prefix) || !nzchar(args$merged_prefix)) stop("--merged_prefix is required.")
if (is.null(args$baseline_prefix) || !nzchar(args$baseline_prefix)) stop("--baseline_prefix is required.")
custom_name <- if (nzchar(args$custom_name)) args$custom_name else basename(args$custom_prefix)

dir.create(dirname(args$merged_prefix), recursive = TRUE, showWarnings = FALSE)

for (chr in seq.int(args$chr_start, args$chr_end)) {
  base_annot_f <- file.path(args$baseline_dir, sprintf("%s.%d.annot.gz", args$baseline_prefix, chr))
  base_ld_f <- file.path(args$baseline_dir, sprintf("%s.%d.l2.ldscore.gz", args$baseline_prefix, chr))
  base_m_f <- file.path(args$baseline_dir, sprintf("%s.%d.l2.M", args$baseline_prefix, chr))
  base_m550_f <- file.path(args$baseline_dir, sprintf("%s.%d.l2.M_5_50", args$baseline_prefix, chr))

  custom_annot_f <- sprintf("%s.%d.annot.gz", args$custom_prefix, chr)
  custom_ld_f <- sprintf("%s.%d.l2.ldscore.gz", args$custom_prefix, chr)
  custom_m_f <- sprintf("%s.%d.l2.M", args$custom_prefix, chr)
  custom_m550_f <- sprintf("%s.%d.l2.M_5_50", args$custom_prefix, chr)

  req_file(base_annot_f); req_file(base_ld_f); req_file(base_m_f); req_file(base_m550_f)
  req_file(custom_annot_f); req_file(custom_ld_f); req_file(custom_m_f); req_file(custom_m550_f)

  out_annot_f <- sprintf("%s.%d.annot.gz", args$merged_prefix, chr)
  out_ld_f <- sprintf("%s.%d.l2.ldscore.gz", args$merged_prefix, chr)
  out_m_f <- sprintf("%s.%d.l2.M", args$merged_prefix, chr)
  out_m550_f <- sprintf("%s.%d.l2.M_5_50", args$merged_prefix, chr)

  # Merge annot: baseline rows are full SNP universe for this chromosome.
  base_annot <- fread(base_annot_f)
  custom_annot <- fread(custom_annot_f)
  if (nrow(base_annot) != nrow(custom_annot)) {
    stop(sprintf("Row mismatch in annot chr%d: baseline=%d custom=%d", chr, nrow(base_annot), nrow(custom_annot)))
  }
  custom_vec <- as.numeric(custom_annot[[ncol(custom_annot)]])
  custom_vec[is.na(custom_vec)] <- 0
  merged_annot <- copy(base_annot)
  merged_annot[, (custom_name) := custom_vec]
  fwrite(merged_annot, out_annot_f, sep = "\t", quote = FALSE)

  # Merge LD scores only when baseline and custom LD files carry the exact same
  # regression SNP universe in the exact same order.
  base_ld <- fread(base_ld_f)
  custom_ld <- fread(custom_ld_f)
  key_cols <- c("CHR", "SNP", "BP")
  if (!all(key_cols %in% names(base_ld))) stop(sprintf("Baseline LD missing key columns chr%d", chr))
  if (!all(key_cols %in% names(custom_ld))) stop(sprintf("Custom LD missing key columns chr%d", chr))
  assert_unique_keys(base_ld, key_cols, "Baseline LD", chr)
  assert_unique_keys(custom_ld, key_cols, "Custom LD", chr)

  custom_val_col <- setdiff(names(custom_ld), key_cols)
  if (length(custom_val_col) == 0) stop(sprintf("Custom LD has no value column chr%d", chr))
  custom_val_col <- custom_val_col[1]

  custom_small <- custom_ld[, .(CHR, SNP, BP, custom_val = as.numeric(get(custom_val_col)))]
  if (anyNA(custom_small$custom_val)) {
    stop(sprintf("Custom LD value column contains NA at chr%d", chr))
  }
  assert_identical_ld_keys(base_ld, custom_small, key_cols, chr)

  merged_ld <- copy(base_ld)
  merged_ld[, (paste0(custom_name, "L2")) := custom_small$custom_val]
  fwrite(merged_ld, out_ld_f, sep = "\t", quote = FALSE)

  # Merge M vectors: append custom one-column M to baseline M vector.
  base_m <- scan(base_m_f, what = double(), quiet = TRUE)
  base_m550 <- scan(base_m550_f, what = double(), quiet = TRUE)
  custom_m <- scan(custom_m_f, what = double(), quiet = TRUE)
  custom_m550 <- scan(custom_m550_f, what = double(), quiet = TRUE)

  if (length(custom_m) < 1 || length(custom_m550) < 1) {
    stop(sprintf("Custom M files are empty at chr%d", chr))
  }

  merged_m <- c(base_m, custom_m[1])
  merged_m550 <- c(base_m550, custom_m550[1])

  write(paste(merged_m, collapse = "\t"), file = out_m_f)
  write(paste(merged_m550, collapse = "\t"), file = out_m550_f)

  cat(sprintf("chr%d merged: %s\n", chr, args$merged_prefix))
}

cat("Done.\n")
