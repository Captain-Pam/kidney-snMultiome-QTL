#!/usr/bin/env Rscript
# Purpose: create chromosome-specific rsID update tables from the finalized public SNP reference by
# direct hg38 chromosome-position matching, and apply them to the per-chromosome PLINK genotype files
# used by individual-level MESC.
# Input:
#   - one autosomal chromosome number via --chr
#   - split genotype BIM/bed/fam prefix from 13_mesc/3_expscore_indiv/1_genotype_by_chr
#   - corrected public SNP reference from dbsnp155_snps_hg38_hg19_rsid_checked
# Output:
#   - rsID update table under 13_mesc/3_expscore_indiv/2_rsid_update_by_chr
#   - rsID-renamed PLINK prefix under 13_mesc/3_expscore_indiv/3_genotype_rsid_by_chr
# Example:
#   ${MESC_RSCRIPT} \
#     3_mesc_indiv/1_prepare_inputs/1_4_prepare_study_rsid_genotype_for_mesc_indiv.R --chr 1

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
RESULT_ROOT <- file.path(mesc_path("MESC_EQTL_DIR"), "13_mesc")
PUBLIC_REF_DIR <- file.path(mesc_path("MESC_DBSNP_DIR"), "gatk/dbsnp155_snps_hg38_hg19_rsid_checked")

source(file.path(ROOT_CODE_DIR, "0_shared", "mesc_prepare_utils.R"))

p <- arg_parser("Prepare chromosome-specific rsID-renamed PLINK genotypes for individual-level MESC.")
p <- add_argument(p, "--chr", type = "integer", help = "Autosomal chromosome number (1-22).")
argv <- parse_args(p)

chr_num <- argv$chr
if (is.na(chr_num) || chr_num < 1L || chr_num > 22L) {
  stop("`--chr` must be an integer from 1 to 22.")
}

raw_prefix <- file.path(
  RESULT_ROOT,
  "3_expscore_indiv",
  "1_genotype_by_chr",
  sprintf("3_final_QCed.chr%d", chr_num)
)
public_ref_file <- file.path(PUBLIC_REF_DIR, sprintf("chr%d.tsv.gz", chr_num))
update_dir <- file.path(RESULT_ROOT, "3_expscore_indiv", "2_rsid_update_by_chr")
renamed_dir <- file.path(RESULT_ROOT, "3_expscore_indiv", "3_genotype_rsid_by_chr")
update_file <- file.path(update_dir, sprintf("chr%d.update_name.txt", chr_num))
summary_file <- file.path(update_dir, sprintf("chr%d.update_name.summary.tsv", chr_num))

dir.create(update_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(renamed_dir, recursive = TRUE, showWarnings = FALSE)

message(sprintf("Preparing rsID update table for chromosome %d ...", chr_num))
message("Step 1: reading split genotype BIM ...")
bim_dt <- fread(
  sprintf("%s.bim", raw_prefix),
  header = FALSE,
  col.names = c("CHR", "SNP", "CM", "BP", "A1", "A2")
)
query_pos <- sort(unique(as.integer(bim_dt$BP)))
query_pos_file <- tempfile(
  pattern = sprintf("chr%d_query_pos_", chr_num),
  tmpdir = update_dir,
  fileext = ".txt"
)
fwrite(data.table(pos_hg38 = query_pos), query_pos_file, col.names = FALSE)

message(sprintf("Step 2: reading corrected public SNP reference for %d BIM positions ...", length(query_pos)))
public_ref_cmd <- sprintf(
  paste0(
    "zcat %s | ",
    "awk -v pos_file=%s 'BEGIN{FS=OFS=\"\\t\"; while ((getline line < pos_file) > 0) pos[line]=1} ",
    "NR==1 {print \"rsid\",\"hg38_chr\",\"hg38_bp\"; next} ",
    "($6 in pos) {print $1,$5,$6}'"
  ),
  shQuote(public_ref_file),
  shQuote(query_pos_file)
)
public_ref_dt <- fread(cmd = public_ref_cmd)
unlink(query_pos_file)
public_ref_dt <- public_ref_dt[, .(
  vcf_chr = as.character(hg38_chr),
  vcf_pos = as.integer(hg38_bp),
  rsid = as.character(rsid)
)]
public_ref_dt <- unique(public_ref_dt)

message("Step 3: matching genotype variants to public rsIDs by hg38 chromosome-position ...")
bim_variants <- prepare_plink_bim_variants_for_matching(bim_dt)
match_dt <- match_plink_variants_to_rsid_by_position(bim_variants, public_ref_dt)
update_dt <- build_plink_update_name_table(match_dt)

summary_dt <- data.table(
  chr = chr_num,
  bim_rows = nrow(bim_dt),
  matched_rows = sum(!is.na(match_dt$rsid)),
  unique_rows = sum(match_dt$rsid_match_type == "unique"),
  ambiguous_rows = sum(match_dt$rsid_match_type == "ambiguous"),
  unmatched_rows = sum(match_dt$rsid_match_type == "unmatched"),
  update_rows = nrow(update_dt)
)

message("Step 4: writing update table and summary ...")
fwrite(update_dt, update_file, sep = "\t", col.names = FALSE)
fwrite(summary_dt, summary_file, sep = "\t")

message(sprintf("Chromosome %d rsID updates written: %d", chr_num, nrow(update_dt)))
