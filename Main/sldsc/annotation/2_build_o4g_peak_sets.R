#!/usr/bin/env Rscript
# Purpose:
#   Build hg38 BED files for open4gene-derived peak annotations by cell type.
#   For each cell type, export the background peaks, linked peaks, and non-linked peaks.
#
# Inputs:
#   --combine_file   Combined peak-gene result table (.txt/.tsv/.gz).
#   --qc_dir         Directory containing qc_details_<celltype>.tsv.gz files.
#   --out_dir        Output directory root for hg38 BED files.
#   --out_summary    Output summary TSV path.
#   --celltypes      Optional comma-separated cell type list. If omitted, infer from qc files.
#   --fdr_cutoff     FDR cutoff used for linked peak candidates (default: 0.05).
#   --chr_keep       Comma-separated chromosomes to keep.
#
# Outputs:
#   <out_dir>/o4g_all_peaks/<celltype>.bed.gz
#   <out_dir>/o4g_linked_peaks/<celltype>.bed.gz
#   <out_dir>/o4g_non_linked_peaks/<celltype>.bed.gz
#   <out_summary> summary TSV with per-cell-type counts.
#
# Example:
#   Rscript \
#     Main/sldsc/annotation/2_build_o4g_peak_sets.R \
#     --combine_file 3_peak2gene/2_verson/3_open4gene_results_2/combine_peak_gene.txt.gz \
#     --qc_dir 3_peak2gene/2_verson/1_data/atac_add_injPT \
#     --out_dir data/sldsc/annotations/hg38/w0 \
#     --out_summary data/sldsc/annotations/manifest/o4g_hg38_summary.tsv

suppressPackageStartupMessages({
  library(argparser)
  library(data.table)
})

# Keep comma-separated CLI arguments easy to reuse across scripts.
split_csv <- function(x) {
  vals <- trimws(unlist(strsplit(x, ",", fixed = TRUE)))
  vals[nzchar(vals)]
}

# Infer cell types from the QC directory when the caller does not provide a list.
infer_celltypes_from_qc <- function(qc_dir) {
  files <- list.files(qc_dir, pattern = "^qc_details_.*\\.tsv\\.gz$", full.names = FALSE)
  if (length(files) == 0L) {
    return(character())
  }
  sub("^qc_details_(.*)\\.tsv\\.gz$", "\\1", files)
}

parse_peak_coords <- function(peaks) {
  coords <- tstrsplit(peaks, "[:-]", perl = TRUE)
  data.table(
    chr = as.character(coords[[1]]),
    start = suppressWarnings(as.integer(coords[[2]])),
    end = suppressWarnings(as.integer(coords[[3]]))
  )
}

build_bed_dt <- function(peaks, chr_keep) {
  peaks <- unique(peaks[!is.na(peaks) & nzchar(peaks)])
  if (length(peaks) == 0L) {
    return(data.table(chr = character(), start = integer(), end = integer()))
  }

  dt <- parse_peak_coords(peaks)
  dt <- dt[!is.na(chr) & !is.na(start) & !is.na(end) & start >= 0L & end > start]
  dt <- dt[chr %in% chr_keep, .(chr, start, end)]
  if (nrow(dt) > 0L) {
    setorder(dt, chr, start, end)
    dt <- unique(dt, by = c("chr", "start", "end"))
  }
  dt
}

write_bed_gz <- function(dt, out_file) {
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  tmp_file <- sub("\\.gz$", "", out_file)
  fwrite(dt, tmp_file, sep = "\t", col.names = FALSE, quote = FALSE)
  system2("gzip", c("-f", tmp_file))
}

parse_keep_flag <- function(x) {
  x_chr <- tolower(trimws(as.character(x)))
  x_chr %in% c("true", "t", "1", "yes", "y")
}

# Parse and validate CLI arguments before any file work starts.
p <- arg_parser("Build hg38 BED files for open4gene peak annotations.")
p <- add_argument(
  p, "--combine_file",
  default = "data/peak_gene_linkage/combine_peak_gene.txt.gz",
  help = "Combined peak-gene result table."
)
p <- add_argument(
  p, "--qc_dir",
  default = "data/peak_gene_linkage/qc_details",
  help = "Directory containing qc_details_<celltype>.tsv.gz files."
)
p <- add_argument(
  p, "--out_dir",
  default = "data/sldsc/annotations/hg38/w0",
  help = "Output root directory for hg38 BED files."
)
p <- add_argument(
  p, "--out_summary",
  default = "data/sldsc/annotations/manifest/o4g_hg38_summary.tsv",
  help = "Output summary TSV path."
)
p <- add_argument(
  p, "--celltypes",
  default = "",
  help = "Comma-separated cell type list. If empty, infer from qc files."
)
p <- add_argument(
  p, "--fdr_cutoff",
  default = 0.05,
  help = "FDR cutoff for linked peak candidates."
)
p <- add_argument(
  p, "--chr_keep",
  default = paste(c(paste0("chr", 1:22), "chrX", "chrY"), collapse = ","),
  help = "Comma-separated chromosomes to keep."
)
args <- parse_args(p)

if (!file.exists(args$combine_file)) {
  stop(sprintf("combine_file not found: %s", args$combine_file))
}
if (!dir.exists(args$qc_dir)) {
  stop(sprintf("qc_dir not found: %s", args$qc_dir))
}

celltypes <- split_csv(args$celltypes)
if (length(celltypes) == 0L) {
  celltypes <- infer_celltypes_from_qc(args$qc_dir)
}
if (length(celltypes) == 0L) {
  stop("No cell types were provided or inferred from qc_dir.")
}

fdr_cutoff <- as.numeric(args$fdr_cutoff)
if (is.na(fdr_cutoff)) {
  stop("--fdr_cutoff must be numeric.")
}

chr_keep <- split_csv(args$chr_keep)
if (length(chr_keep) == 0L) {
  stop("--chr_keep cannot be empty.")
}

dir.create(args$out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(args$out_summary), recursive = TRUE, showWarnings = FALSE)

# Load the combined open4gene table once, then subset by cell type in the loop.
combine_dt <- fread(
  args$combine_file,
  select = c("Peak", "Celltype", "zero_FDR", "count_FDR"),
  showProgress = FALSE
)
if (nrow(combine_dt) == 0L) {
  stop("combine_file is empty.")
}

combine_dt[, `:=`(
  Peak = as.character(Peak),
  Celltype = as.character(Celltype),
  zero_FDR = suppressWarnings(as.numeric(zero_FDR)),
  count_FDR = suppressWarnings(as.numeric(count_FDR))
)]
combine_dt <- combine_dt[!is.na(Peak) & !is.na(Celltype) & nzchar(Peak) & nzchar(Celltype)]

summary_list <- vector("list", length(celltypes))

for (i in seq_along(celltypes)) {
  ct <- celltypes[[i]]
  qc_file <- file.path(args$qc_dir, sprintf("qc_details_%s.tsv.gz", ct))
  all_out <- file.path(args$out_dir, "o4g_all_peaks", sprintf("%s.bed", ct))
  linked_out <- file.path(args$out_dir, "o4g_linked_peaks", sprintf("%s.bed", ct))
  non_linked_out <- file.path(args$out_dir, "o4g_non_linked_peaks", sprintf("%s.bed", ct))

  if (!file.exists(qc_file)) {
    warning(sprintf("Missing qc input for %s: %s", ct, qc_file))
    summary_list[[i]] <- data.table(
      annotation_source = "open4gene",
      cell_type = ct,
      qc_file = qc_file,
      combine_file = args$combine_file,
      all_output_file = paste0(all_out, ".gz"),
      linked_output_file = paste0(linked_out, ".gz"),
      non_linked_output_file = paste0(non_linked_out, ".gz"),
      status = "missing_input",
      n_background_input_rows = 0L,
      n_background_peaks = 0L,
      n_linked_candidate_before_intersect = 0L,
      n_linked_not_in_background = 0L,
      n_linked_peaks = 0L,
      n_non_linked_peaks = 0L
    )
    next
  }

  qc_dt <- fread(qc_file, showProgress = FALSE)
  if (nrow(qc_dt) == 0L) {
    summary_list[[i]] <- data.table(
      annotation_source = "open4gene",
      cell_type = ct,
      qc_file = qc_file,
      combine_file = args$combine_file,
      all_output_file = paste0(all_out, ".gz"),
      linked_output_file = paste0(linked_out, ".gz"),
      non_linked_output_file = paste0(non_linked_out, ".gz"),
      status = "empty_input",
      n_background_input_rows = 0L,
      n_background_peaks = 0L,
      n_linked_candidate_before_intersect = 0L,
      n_linked_not_in_background = 0L,
      n_linked_peaks = 0L,
      n_non_linked_peaks = 0L
    )
    next
  }

  # Build the background universe from QC-passed peaks for this cell type.
  qc_names_lc <- tolower(names(qc_dt))
  peak_idx <- match("peak", qc_names_lc)
  keep_idx <- match("keep_ct", qc_names_lc)
  if (is.na(peak_idx)) {
    peak_idx <- 1L
  }
  if (is.na(keep_idx)) {
    keep_idx <- 2L
  }
  if (peak_idx > ncol(qc_dt) || keep_idx > ncol(qc_dt)) {
    stop(sprintf("Cannot infer peak/keep_ct columns from qc file: %s", qc_file))
  }

  background_input <- data.table(
    peak = as.character(qc_dt[[peak_idx]]),
    keep_ct = parse_keep_flag(qc_dt[[keep_idx]])
  )
  background_input <- background_input[keep_ct == TRUE & !is.na(peak) & nzchar(peak)]
  n_background_input_rows <- nrow(background_input)
  background_peaks <- unique(background_input$peak)

  # Linked candidates are defined at the peak-gene row level, then collapsed to unique peaks.
  combine_ct <- combine_dt[Celltype == ct]
  linked_candidates <- unique(combine_ct[
    !is.na(zero_FDR) & !is.na(count_FDR) &
      (zero_FDR < fdr_cutoff | count_FDR < fdr_cutoff),
    Peak
  ])
  n_linked_candidate_before_intersect <- length(linked_candidates)
  n_linked_not_in_background <- sum(!linked_candidates %in% background_peaks)
  linked_peaks <- intersect(linked_candidates, background_peaks)
  non_linked_peaks <- setdiff(background_peaks, linked_peaks)

  # Convert the three peak sets into sorted BED intervals with unique coordinates.
  all_dt <- build_bed_dt(background_peaks, chr_keep)
  linked_dt <- build_bed_dt(linked_peaks, chr_keep)
  non_linked_dt <- build_bed_dt(non_linked_peaks, chr_keep)

  write_bed_gz(all_dt, all_out)
  write_bed_gz(linked_dt, linked_out)
  write_bed_gz(non_linked_dt, non_linked_out)

  # Keep both raw candidate counts and final in-background counts for QC review.
  summary_list[[i]] <- data.table(
    annotation_source = "open4gene",
    cell_type = ct,
    qc_file = qc_file,
    combine_file = args$combine_file,
    all_output_file = paste0(all_out, ".gz"),
    linked_output_file = paste0(linked_out, ".gz"),
    non_linked_output_file = paste0(non_linked_out, ".gz"),
    status = "ok",
    n_background_input_rows = n_background_input_rows,
    n_background_peaks = nrow(all_dt),
    n_linked_candidate_before_intersect = n_linked_candidate_before_intersect,
    n_linked_not_in_background = n_linked_not_in_background,
    n_linked_peaks = nrow(linked_dt),
    n_non_linked_peaks = nrow(non_linked_dt)
  )
}

summary_dt <- rbindlist(summary_list, fill = TRUE)
fwrite(summary_dt, args$out_summary, sep = "\t", quote = FALSE, na = "NA")

cat(sprintf("[DONE] open4gene hg38 BED build complete.\n"))
cat(sprintf("Output dir: %s\n", args$out_dir))
cat(sprintf("Summary: %s\n", args$out_summary))
