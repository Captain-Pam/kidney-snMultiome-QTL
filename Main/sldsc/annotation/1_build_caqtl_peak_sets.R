#!/usr/bin/env Rscript
# Purpose:
#   Build hg38 BED files for caQTL-derived peak sets by cell type.
#   Export all converged peaks, significant caPeaks, and non-caPeaks.
#
# Inputs:
#   --collect_root  Root directory containing `full_peer2_none/`.
#   --celltypes     Comma-separated cell type list.
#   --fdr_cutoff    FDR cutoff used to select caPeaks files (default: 0.1).
#   --chr_keep      Comma-separated chromosomes to keep.
#
# Outputs:
#   --out_root      BED files under:
#                   <out_root>/hg38/w0/caqtl_all_peaks/<celltype>.bed.gz
#                   <out_root>/hg38/w0/caqtl_peaks/<celltype>.bed.gz
#                   <out_root>/hg38/w0/caqtl_non_peaks/<celltype>.bed.gz
#   --out_summary   TSV summary with per-cell-type counts.
#
# Example:
#   Rscript \
#     Main/sldsc/annotation/1_build_caqtl_peak_sets.R \
#     --collect_root data/caqtl/collect_results \
#     --out_root data/sldsc/annotations \
#     --celltypes PTS,injPT \
#     --fdr_cutoff 0.1

suppressPackageStartupMessages({
  library(argparser)
  library(data.table)
})

# Keep comma-separated CLI arguments easy to reuse across scripts.
split_csv <- function(x) {
  out <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  out[out != ""]
}

# caQTL peak names are stored as chr-start-end Feature_ID strings.
parse_peak_coords <- function(peak_vec) {
  coords <- tstrsplit(peak_vec, "-", fixed = TRUE)
  data.table(
    chr = as.character(coords[[1]]),
    start = suppressWarnings(as.integer(coords[[2]])),
    end = suppressWarnings(as.integer(coords[[3]]))
  )
}

format_cutoff <- function(x) {
  format(as.numeric(x), trim = TRUE, scientific = FALSE)
}

default_celltypes <- paste(
  c("CNT_CD_PC", "DCT", "DTL_ATL", "EC", "IC", "Immune", "PEC", "PTS", "Podocyte", "Stromal", "TAL", "injPT"),
  collapse = ","
)
default_chr_keep <- paste(c(paste0("chr", 1:22), "chrX", "chrY"), collapse = ",")
default_out_root <- "data/sldsc/annotations"
default_out_summary <- file.path(default_out_root, "manifest", "caqtl_peak_sets_hg38_summary.tsv")

rasqual_header <- c(
  "Feature_ID", "rs_ID", "Chromosome", "SNP_position", "Ref_allele", "Alt_allele",
  "Allele_frequency", "HWE_Chi-square_statistic", "Imputation_quality_score",
  "Log_10_BH_Qvalue", "Chi-square_statistic", "Effect_size",
  "Sequencing_mapping_error_rate", "Reference_allele_mapping_bias", "Overdispersion",
  "SNP_ID_within_region", "Num_feature_SNPs", "Num_tested_SNPs",
  "Num_iterations_null", "Num_iterations_alternative", "tie_lead_SNP",
  "Log_likelihood_null", "Convergence_status",
  "Squared_correlation_genotypes_fSNPs", "Squared_correlation_genotypes_rSNP"
)

# Parse and validate CLI arguments before any file work starts.
p <- arg_parser("Build hg38 BED files for caQTL peak sets.")
p <- add_argument(p, "--collect_root",
  default = "data/caqtl/collect_results",
  help = "Root directory containing full_peer2_none."
)
p <- add_argument(p, "--out_root",
  default = default_out_root,
  help = "Output root directory."
)
p <- add_argument(p, "--out_summary",
  default = default_out_summary,
  help = "Output summary TSV path."
)
p <- add_argument(p, "--celltypes",
  default = default_celltypes,
  help = "Comma-separated cell types."
)
p <- add_argument(p, "--fdr_cutoff",
  default = 0.1,
  help = "FDR cutoff used to select caPeaks files."
)
p <- add_argument(p, "--chr_keep",
  default = default_chr_keep,
  help = "Comma-separated chromosomes to keep."
)
args <- parse_args(p)

if (!dir.exists(args$collect_root)) {
  stop(sprintf("collect_root does not exist: %s", args$collect_root))
}

celltypes <- split_csv(args$celltypes)
chr_keep <- split_csv(args$chr_keep)
fdr_cutoff <- as.numeric(args$fdr_cutoff)
if (identical(args$out_summary, default_out_summary) && !identical(args$out_root, default_out_root)) {
  args$out_summary <- file.path(args$out_root, "manifest", "caqtl_peak_sets_hg38_summary.tsv")
}
if (length(celltypes) == 0L) {
  stop("No cell types were provided via --celltypes.")
}
if (is.na(fdr_cutoff)) {
  stop("--fdr_cutoff must be numeric.")
}

dir.create(file.path(args$out_root, "hg38", "w0"), recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(args$out_summary), recursive = TRUE, showWarnings = FALSE)

summary_list <- vector("list", length(celltypes))
cutoff_tag <- format_cutoff(fdr_cutoff)

for (i in seq_along(celltypes)) {
  ct <- celltypes[[i]]
  all_file <- file.path(args$collect_root, "full_peer2_none", sprintf("rasqual_%s_full_peer2_none_merged.txt", ct))
  capeak_file <- file.path(args$collect_root, "full_peer2_none", sprintf("%s_full_caPeaks_FDR%s.tsv", ct, cutoff_tag))

  out_all <- file.path(args$out_root, "hg38", "w0", "caqtl_all_peaks", sprintf("%s.bed", ct))
  out_peak <- file.path(args$out_root, "hg38", "w0", "caqtl_peaks", sprintf("%s.bed", ct))
  out_non <- file.path(args$out_root, "hg38", "w0", "caqtl_non_peaks", sprintf("%s.bed", ct))

  if (!file.exists(all_file)) {
    warning(sprintf("Missing input for %s: %s", ct, all_file))
    summary_list[[i]] <- data.table(
      annotation_type = "caqtl",
      cell_type = ct,
      input_all_file = all_file,
      input_peak_file = capeak_file,
      status = "missing_input",
      n_all_input_rows = 0L,
      n_all_peaks = 0L,
      n_caqtl_candidate_before_intersect = 0L,
      n_caqtl_peaks = 0L,
      n_caqtl_not_in_background = 0L,
      n_non_peaks = 0L
    )
    next
  }
  if (!file.exists(capeak_file)) {
    warning(sprintf("Missing input for %s: %s", ct, capeak_file))
    summary_list[[i]] <- data.table(
      annotation_type = "caqtl",
      cell_type = ct,
      input_all_file = all_file,
      input_peak_file = capeak_file,
      status = "missing_input",
      n_all_input_rows = 0L,
      n_all_peaks = 0L,
      n_caqtl_candidate_before_intersect = 0L,
      n_caqtl_peaks = 0L,
      n_caqtl_not_in_background = 0L,
      n_non_peaks = 0L
    )
    next
  }

  # The background universe is the set of converged peaks from the full model output.
  all_dt <- fread(all_file, header = FALSE)
  if (ncol(all_dt) != length(rasqual_header)) {
    stop(sprintf("Unexpected column count in %s: %d", all_file, ncol(all_dt)))
  }
  names(all_dt) <- rasqual_header
  all_dt <- all_dt[Convergence_status == 0]
  n_all_input_rows <- nrow(all_dt)
  all_peaks <- unique(all_dt[!is.na(Feature_ID) & Feature_ID != "", .(Feature_ID)])
  all_coords <- parse_peak_coords(all_peaks$Feature_ID)
  all_dt_bed <- cbind(all_coords, all_peaks[, .(Feature_ID)])
  all_dt_bed <- all_dt_bed[!is.na(chr) & !is.na(start) & !is.na(end) & start >= 0L & end > start]
  all_dt_bed <- all_dt_bed[chr %in% chr_keep, .(chr, start, end)]
  setorder(all_dt_bed, chr, start, end)
  all_dt_bed <- unique(all_dt_bed, by = c("chr", "start", "end"))

  # Significant caPeaks come from the precomputed full_caPeaks table at the selected cutoff.
  peak_dt <- fread(capeak_file)
  if (!("Feature_ID" %in% names(peak_dt))) {
    stop(sprintf("Missing Feature_ID column in %s", capeak_file))
  }
  peak_dt <- peak_dt[!is.na(Feature_ID) & Feature_ID != "", .(Feature_ID)]
  peak_dt <- unique(peak_dt)
  n_caqtl_candidate_before_intersect <- nrow(peak_dt)
  peak_coords <- parse_peak_coords(peak_dt$Feature_ID)
  peak_dt_bed <- cbind(peak_coords, peak_dt)
  peak_dt_bed <- peak_dt_bed[!is.na(chr) & !is.na(start) & !is.na(end) & start >= 0L & end > start]
  peak_dt_bed <- peak_dt_bed[chr %in% chr_keep, .(chr, start, end, Feature_ID)]
  peak_dt_bed <- unique(peak_dt_bed, by = c("chr", "start", "end"))

  # Compare by genomic interval so repeated SNP rows for one peak still collapse correctly.
  all_key_dt <- data.table(peak_key = paste(all_dt_bed$chr, all_dt_bed$start, all_dt_bed$end, sep = "-"))
  peak_key_dt <- data.table(peak_key = paste(peak_dt_bed$chr, peak_dt_bed$start, peak_dt_bed$end, sep = "-"))

  final_peak_keys <- intersect(all_key_dt$peak_key, peak_key_dt$peak_key)
  non_peak_keys <- setdiff(all_key_dt$peak_key, final_peak_keys)
  n_caqtl_peaks <- length(final_peak_keys)
  n_caqtl_not_in_background <- n_caqtl_candidate_before_intersect - n_caqtl_peaks
  n_non_peaks <- length(non_peak_keys)

  final_peak_dt <- peak_dt_bed[paste(chr, start, end, sep = "-") %in% final_peak_keys, .(chr, start, end)]
  non_peak_dt <- all_dt_bed[paste(chr, start, end, sep = "-") %in% non_peak_keys, .(chr, start, end)]

  # Export the background, significant, and complement sets as separate BED files.
  dir.create(dirname(out_all), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(out_peak), recursive = TRUE, showWarnings = FALSE)
  dir.create(dirname(out_non), recursive = TRUE, showWarnings = FALSE)
  fwrite(all_dt_bed, out_all, sep = "\t", col.names = FALSE, quote = FALSE)
  fwrite(final_peak_dt, out_peak, sep = "\t", col.names = FALSE, quote = FALSE)
  fwrite(non_peak_dt, out_non, sep = "\t", col.names = FALSE, quote = FALSE)
  system2("gzip", c("-f", out_all))
  system2("gzip", c("-f", out_peak))
  system2("gzip", c("-f", out_non))

  # Keep both candidate and in-background counts so the caller can review set consistency.
  summary_list[[i]] <- data.table(
    annotation_type = "caqtl",
    cell_type = ct,
    input_all_file = all_file,
    input_peak_file = capeak_file,
    status = "ok",
    n_all_input_rows = n_all_input_rows,
    n_all_peaks = nrow(all_dt_bed),
    n_caqtl_candidate_before_intersect = n_caqtl_candidate_before_intersect,
    n_caqtl_peaks = n_caqtl_peaks,
    n_caqtl_not_in_background = n_caqtl_not_in_background,
    n_non_peaks = n_non_peaks
  )
}

summary_dt <- rbindlist(summary_list, fill = TRUE)
fwrite(summary_dt, args$out_summary, sep = "\t", quote = FALSE, na = "NA")

cat(sprintf("[DONE] caQTL hg38 BED build complete.\n"))
cat(sprintf("Output root: %s\n", args$out_root))
cat(sprintf("Summary: %s\n", args$out_summary))
