#!/usr/bin/env Rscript
# Purpose: build per-target-chromosome transfer tables that convert the hg38 rsID-renamed 1000G EUR
# reference panel into an hg19 EUR panel by looking up each rsID in the corrected public SNP reference.
# Input:
#   - one autosomal target chromosome number via --chr
#   - source hg38 EUR BIM files from 1KGP/hg38/EUR_ref_rsid/chr{1..22}
#   - corrected public SNP reference from dbsnp155_snps_hg38_hg19_rsid_checked/chr{1..22}.tsv.gz
# Output:
#   - one transfer manifest and one summary table under 1KGP/hg19/EUR_ref_rsid_hg19/1_transfer_tables/chr{N}
# Example:
#   ${MESC_RSCRIPT} \
#     3_mesc_indiv/1_prepare_inputs/1_6_prepare_1kgp_eur_ref_hg19_from_public_ref.R --chr 1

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

ROOT_CODE_DIR <- file.path(mesc_path("MESC_CODE_DIR"), "eqtl")
SOURCE_REF_DIR <- file.path(mesc_path("MESC_PANEL_DIR"), "hg38/EUR_ref_rsid")
TARGET_REF_DIR <- file.path(mesc_path("MESC_PANEL_DIR"), "hg19/EUR_ref_rsid_hg19")
PUBLIC_REF_DIR <- file.path(mesc_path("MESC_DBSNP_DIR"), "gatk/dbsnp155_snps_hg38_hg19_rsid_checked")

source(file.path(ROOT_CODE_DIR, "0_shared", "mesc_prepare_utils.R"))

load_public_ref_hg19_subset_by_rsid <- function(public_ref_file, rsid_values, tmpdir) {
  rsid_file <- tempfile(pattern = "1kgp_hg19_query_rsid_", tmpdir = tmpdir, fileext = ".txt")
  rsid_dt <- data.table(rsid = sort(unique(as.character(rsid_values))))
  rsid_dt <- rsid_dt[grepl("^rs[0-9]+$", rsid)]
  fwrite(rsid_dt, rsid_file, col.names = FALSE)

  cmd <- sprintf(
    paste0(
      "zcat %s | ",
      "awk -v rsid_file=%s 'BEGIN{FS=OFS=\"\\t\"; while ((getline line < rsid_file) > 0) keep[line]=1} ",
      "NR==1 {print \"rsid\",\"hg19_chr\",\"hg19_bp\"; next} ",
      "($1 in keep) {print $1,$7,$8}'"
    ),
    shQuote(public_ref_file),
    shQuote(rsid_file)
  )
  dt <- fread(cmd = cmd)
  unlink(rsid_file)
  if (nrow(dt) == 0L) {
    return(data.table(
      rsid = character(),
      hg19_chr_num = integer(),
      hg19_bp = integer()
    ))
  }
  out <- dt[, .(rsid = as.character(rsid), hg19_chr_num = as.integer(hg19_chr), hg19_bp = as.integer(hg19_bp))]
  unique(out)
}

p <- arg_parser("Prepare transfer tables for an hg19 1KGP EUR reference chromosome from the corrected public reference.")
p <- add_argument(p, "--chr", type = "integer", help = "Target autosomal hg19 chromosome number (1-22).")
argv <- parse_args(p)

target_chr <- argv$chr
if (is.na(target_chr) || target_chr < 1L || target_chr > 22L) {
  stop("`--chr` must be an integer from 1 to 22.")
}

transfer_chr_dir <- file.path(TARGET_REF_DIR, "1_transfer_tables", sprintf("chr%d", target_chr))
dir.create(transfer_chr_dir, recursive = TRUE, showWarnings = FALSE)

manifest_rows <- vector("list", length = 22L)
summary_rows <- vector("list", length = 22L)

message(sprintf("Preparing hg19 EUR transfer tables for target chromosome %d ...", target_chr))

for (source_chr in 1:22) {
  message(sprintf("Scanning source hg38 chromosome %d ...", source_chr))
  source_prefix <- file.path(SOURCE_REF_DIR, sprintf("chr%d", source_chr))
  public_ref_file <- file.path(PUBLIC_REF_DIR, sprintf("chr%d.tsv.gz", source_chr))

  bim_dt <- fread(
    sprintf("%s.bim", source_prefix),
    header = FALSE,
    col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2")
  )
  duplicate_id_dt <- find_duplicated_plink_variant_ids(bim_dt)
  public_ref_dt <- load_public_ref_hg19_subset_by_rsid(public_ref_file, bim_dt$SNP, transfer_chr_dir)
  public_ref_dt <- public_ref_dt[hg19_chr_num == target_chr]

  transfer_dt <- match_plink_variants_to_hg19_by_rsid(bim_dt, public_ref_dt)
  unique_dt <- transfer_dt[
    transfer_match_type == "unique" &
      !is.na(hg19_chr_num) &
      !is.na(hg19_bp),
    .(variant_id, hg19_chr_num, hg19_bp)
  ]
  if (nrow(duplicate_id_dt) > 0L) {
    unique_dt <- unique_dt[!variant_id %in% duplicate_id_dt$old_id]
  }

  map_update_dt <- unique_dt[, .(old_id = variant_id, new_bp = as.integer(hg19_bp))]
  chr_update_dt <- unique_dt[, .(old_id = variant_id, new_chr = as.character(hg19_chr_num))]
  extract_dt <- unique_dt[, .(old_id = variant_id)]

  extract_file <- file.path(transfer_chr_dir, sprintf("source_chr%d.extract.txt", source_chr))
  map_file <- file.path(transfer_chr_dir, sprintf("source_chr%d.update_map.txt", source_chr))
  chr_file <- file.path(transfer_chr_dir, sprintf("source_chr%d.update_chr.txt", source_chr))
  piece_prefix <- file.path(transfer_chr_dir, sprintf("source_chr%d", source_chr))

  fwrite(extract_dt, extract_file, sep = "\t", col.names = FALSE)
  fwrite(map_update_dt, map_file, sep = "\t", col.names = FALSE)
  fwrite(chr_update_dt, chr_file, sep = "\t", col.names = FALSE)

  manifest_rows[[source_chr]] <- if (nrow(unique_dt) > 0L) {
    data.table(
      target_chr = target_chr,
      source_chr = source_chr,
      source_prefix = source_prefix,
      piece_prefix = piece_prefix,
      extract_file = extract_file,
      update_map_file = map_file,
      update_chr_file = chr_file,
      transfer_rows = nrow(unique_dt)
    )
  } else {
    NULL
  }

  summary_rows[[source_chr]] <- data.table(
    target_chr = target_chr,
    source_chr = source_chr,
    bim_rows = nrow(bim_dt),
    duplicated_source_id_rows = nrow(duplicate_id_dt),
    rsid_matched_rows = sum(transfer_dt$transfer_match_type %in% c("unique", "missing_hg19", "ambiguous")),
    transferred_rows = nrow(unique_dt),
    missing_hg19_rows = sum(transfer_dt$transfer_match_type == "missing_hg19"),
    ambiguous_rows = sum(transfer_dt$transfer_match_type == "ambiguous"),
    unmatched_rows = sum(transfer_dt$transfer_match_type == "unmatched")
  )
}

manifest_dt <- rbindlist(manifest_rows, use.names = TRUE, fill = TRUE)
summary_dt <- rbindlist(summary_rows, use.names = TRUE, fill = TRUE)

manifest_file <- file.path(transfer_chr_dir, "piece_manifest.tsv")
summary_file <- file.path(transfer_chr_dir, sprintf("chr%d.transfer.summary.tsv", target_chr))
fwrite(manifest_dt, manifest_file, sep = "\t")
fwrite(summary_dt, summary_file, sep = "\t")

message(sprintf(
  "Target chromosome %d transfer manifest written with %d source pieces",
  target_chr,
  nrow(manifest_dt)
))
