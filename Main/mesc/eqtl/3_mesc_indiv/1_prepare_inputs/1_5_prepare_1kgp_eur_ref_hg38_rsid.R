#!/usr/bin/env Rscript
# Purpose: create chromosome-specific rsID update tables for the hg38 1000G EUR reference panel and
# prepare conservative rsID-renamed PLINK outputs for MESC `--geno-bfile`.
# Input:
#   - one autosomal chromosome number via --chr
#   - one source BIM/bed/fam prefix from 1KGP/hg38/EUR_ref/chr{N}
#   - one corrected public SNP reference file from dbsnp155_snps_hg38_hg19_rsid_checked/chr{N}.tsv.gz
# Output:
#   - one update table and one update summary under 1KGP/hg38/EUR_ref_rsid/1_update_tables
# Example:
#   ${MESC_RSCRIPT} \
#     3_mesc_indiv/1_prepare_inputs/1_5_prepare_1kgp_eur_ref_hg38_rsid.R --chr 1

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
SOURCE_REF_DIR <- file.path(mesc_path("MESC_PANEL_DIR"), "hg38/EUR_ref")
TARGET_REF_DIR <- file.path(mesc_path("MESC_PANEL_DIR"), "hg38/EUR_ref_rsid")
PUBLIC_REF_DIR <- file.path(mesc_path("MESC_DBSNP_DIR"), "gatk/dbsnp155_snps_hg38_hg19_rsid_checked")

source(file.path(ROOT_CODE_DIR, "0_shared", "mesc_prepare_utils.R"))

load_public_ref_rsid_subset <- function(public_ref_file, pos_values, tmpdir) {
  pos_file <- tempfile(pattern = "1kgp_hg38_query_pos_", tmpdir = tmpdir, fileext = ".txt")
  fwrite(data.table(pos_hg38 = sort(unique(as.integer(pos_values)))), pos_file, col.names = FALSE)

  cmd <- sprintf(
    paste0(
      "zcat %s | ",
      "awk -v pos_file=%s 'BEGIN{FS=OFS=\"\\t\"; while ((getline line < pos_file) > 0) pos[line]=1} ",
      "NR==1 {print \"rsid\",\"hg38_chr\",\"hg38_bp\"; next} ",
      "($6 in pos) {print $1,$5,$6}'"
    ),
    shQuote(public_ref_file),
    shQuote(pos_file)
  )
  dt <- fread(cmd = cmd)
  unlink(pos_file)
  if (nrow(dt) == 0L) {
    return(data.table(vcf_chr = character(), vcf_pos = integer(), rsid = character()))
  }
  out <- dt[, .(
    vcf_chr = as.character(hg38_chr),
    vcf_pos = as.integer(hg38_bp),
    rsid = as.character(rsid)
  )]
  unique(out)
}

p <- arg_parser("Prepare chromosome-specific rsID-renamed hg38 1KGP EUR reference files for individual-level MESC.")
p <- add_argument(p, "--chr", type = "integer", help = "Autosomal chromosome number (1-22).")
argv <- parse_args(p)

chr_num <- argv$chr
if (is.na(chr_num) || chr_num < 1L || chr_num > 22L) {
  stop("`--chr` must be an integer from 1 to 22.")
}

source_prefix <- file.path(SOURCE_REF_DIR, sprintf("chr%d", chr_num))
public_ref_file <- file.path(PUBLIC_REF_DIR, sprintf("chr%d.tsv.gz", chr_num))
update_dir <- file.path(TARGET_REF_DIR, "1_update_tables")
dir.create(update_dir, recursive = TRUE, showWarnings = FALSE)

update_file <- file.path(update_dir, sprintf("chr%d.update_name.txt", chr_num))
summary_file <- file.path(update_dir, sprintf("chr%d.update_name.summary.tsv", chr_num))
extract_file <- file.path(update_dir, sprintf("chr%d.extract_unique_source_ids.txt", chr_num))

message(sprintf("Preparing hg38 EUR rsID update table for chromosome %d ...", chr_num))
message("Step 1: reading EUR reference BIM ...")
bim_dt <- fread(
  sprintf("%s.bim", source_prefix),
  header = FALSE,
  col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2")
)
duplicate_id_dt <- find_duplicated_plink_variant_ids(bim_dt)
extract_dt <- unique(bim_dt[!SNP %in% duplicate_id_dt$old_id, .(old_id = as.character(SNP))])

message("Step 2: reading corrected public reference rows for matching positions ...")
public_ref_dt <- load_public_ref_rsid_subset(public_ref_file, bim_dt$BP, update_dir)

message("Step 3: resolving one rsID per hg38 position ...")
bim_variants <- prepare_plink_bim_variants_for_matching(bim_dt)
match_dt <- match_plink_variants_to_rsid_by_position_only(bim_variants, public_ref_dt)
update_dt <- build_plink_update_name_table(match_dt)

summary_dt <- data.table(
  chr = chr_num,
  bim_rows = nrow(bim_dt),
  duplicated_source_id_rows = nrow(duplicate_id_dt),
  extracted_source_id_rows = nrow(extract_dt),
  matched_rows = sum(!is.na(match_dt$rsid)),
  unique_rows = sum(match_dt$rsid_match_type == "unique"),
  ambiguous_rows = sum(match_dt$rsid_match_type == "ambiguous"),
  unmatched_rows = sum(match_dt$rsid_match_type == "unmatched"),
  update_rows = nrow(update_dt)
)

message("Step 4: writing hg38 EUR rsID update files ...")
fwrite(extract_dt, extract_file, sep = "\t", col.names = FALSE)
fwrite(update_dt, update_file, sep = "\t", col.names = FALSE)
fwrite(summary_dt, summary_file, sep = "\t")

message(sprintf("Chromosome %d hg38 EUR rsID update rows written: %d", chr_num, nrow(update_dt)))
