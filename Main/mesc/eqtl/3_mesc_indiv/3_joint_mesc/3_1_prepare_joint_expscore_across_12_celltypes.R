#!/usr/bin/env Rscript
# Purpose: validate one chromosome of official MESC meta-analyzed joint expscore outputs across the
# 12 kidney cell types and write a compact summary table for downstream tracking.
# Input:
#   - --chr: chromosome number
#   - --group-label: output group label
#   - --celltypes-file: one cell type name per line
#   - --expscore-root: root directory of per-cell-type expscore outputs
#   - --out-prefix: output prefix produced by official `meta_analyze_weights.py` before chromosome suffixing
# Output:
#   - one summary TSV next to the joint `.expscore.gz`, `.gannot.gz`, `.hsq`, `.G`, and `.ave_h2cis` files
# Example:
#   ${MESC_RSCRIPT} \
#     3_mesc_indiv/3_joint_mesc/3_1_prepare_joint_expscore_across_12_celltypes.R \
#     --chr 1 \
#     --group-label kidney_12celltypes \
#     --celltypes-file 3_mesc_indiv/0_config/celltypes.txt \
#     --expscore-root ${MESC_EQTL_DIR}/13_mesc/3_expscore_indiv/4_expscore_by_celltype \
#     --out-prefix ${MESC_EQTL_DIR}/13_mesc/4_h2med/3_joint_expscore_by_group/kidney_12celltypes/1/kidney_12celltypes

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

read_numeric_vector_file <- function(path) {
  # MESC writes `.G` and `.ave_h2cis` as one-line numeric vectors rather than tables.
  vals <- scan(path, what = numeric(), quiet = TRUE)
  as.numeric(vals)
}

read_expscore_skeleton <- function(prefix, chr_num) {
  # Only read the SNP skeleton columns. These should be shared across all cell types
  # because they were generated from the same genotype panel and HM3 keep list.
  expscore_file <- sprintf("%s.%s.expscore.gz", prefix, chr_num)
  fread(expscore_file, select = c("CHR", "SNP", "BP"), showProgress = FALSE)
}

# Verify that all per-cell-type expscore files share exactly the same SNP skeleton
# for the requested chromosome. The first cell type is treated as the reference.
assert_identical_skeletons <- function(celltypes, expscore_root, chr_num) {
  ref_prefix <- file.path(expscore_root, celltypes[[1]], as.character(chr_num), celltypes[[1]])
  ref_dt <- read_expscore_skeleton(ref_prefix, chr_num)

  if (length(celltypes) == 1L) {
    return(ref_dt)
  }

  for (celltype in celltypes[-1]) {
    prefix <- file.path(expscore_root, celltype, as.character(chr_num), celltype)
    current_dt <- read_expscore_skeleton(prefix, chr_num)
    if (!isTRUE(all.equal(ref_dt, current_dt, check.attributes = FALSE))) {
      stop(sprintf(
        "Per-cell-type expscore SNP skeleton mismatch detected for chr%s at %s",
        chr_num,
        celltype
      ), call. = FALSE)
    }
  }

  ref_dt
}

parser <- arg_parser("Validate one chromosome of official joint MESC expscore outputs and write a summary")
parser <- add_argument(parser, "--chr", help = "Autosomal chromosome number")
parser <- add_argument(parser, "--group-label", default = "kidney_12celltypes", help = "Joint output label")
parser <- add_argument(parser, "--celltypes-file", help = "Path to one-celltype-per-line file")
parser <- add_argument(parser, "--expscore-root", help = "Root directory of per-cell-type expscore outputs")
parser <- add_argument(parser, "--out-prefix", help = "Output prefix produced by meta_analyze_weights.py")
args <- parse_args(parser)

required_args <- c("chr", "celltypes_file", "expscore_root", "out_prefix")
missing_args <- required_args[vapply(required_args, function(x) is.null(args[[x]]), logical(1))]
if (length(missing_args) > 0L) {
  stop(sprintf("Missing required arguments: %s", paste(missing_args, collapse = ", ")), call. = FALSE)
}

chr_num <- as.integer(args$chr)
if (is.na(chr_num) || !chr_num %in% 1:22) {
  stop("--chr must be an integer from 1 to 22", call. = FALSE)
}

celltypes <- fread(args$celltypes_file, header = FALSE, col.names = "celltype", showProgress = FALSE)[["celltype"]]
celltypes <- as.character(celltypes[nzchar(celltypes)])
if (length(celltypes) == 0L) {
  stop("Resolved zero cell types from --celltypes-file", call. = FALSE)
}

message(sprintf("Step 1: validating shared chr%s SNP skeleton across %d cell types...", chr_num, length(celltypes)))
reference_skeleton <- assert_identical_skeletons(celltypes, args$expscore_root, chr_num)

message("Step 2: reading official joint outputs...")
joint_expscore_file <- sprintf("%s.%s.expscore.gz", args$out_prefix, chr_num)
joint_gannot_file <- sprintf("%s.%s.gannot.gz", args$out_prefix, chr_num)
joint_hsq_file <- paste0(args$out_prefix, ".hsq")
joint_G_file <- sprintf("%s.%s.G", args$out_prefix, chr_num)
joint_ave_h2cis_file <- sprintf("%s.%s.ave_h2cis", args$out_prefix, chr_num)

joint_expscore_dt <- fread(joint_expscore_file, showProgress = FALSE)
joint_gannot_dt <- fread(joint_gannot_file, showProgress = FALSE)
joint_hsq_dt <- fread(joint_hsq_file, showProgress = FALSE)
joint_G <- read_numeric_vector_file(joint_G_file)
joint_ave_h2cis <- read_numeric_vector_file(joint_ave_h2cis_file)

# Under the official multi-condition interface, the joint expscore must expose the
# shared bin names `Cis_herit_bin_1..K` rather than cell-type-prefixed columns.
joint_ann_names <- setdiff(names(joint_expscore_dt), c("CHR", "SNP", "BP"))
expected_ann_names <- paste0("Cis_herit_bin_", seq_len(length(joint_ann_names)))

message("Step 3: validating official meta-analyzed output structure...")
if (!identical(joint_ann_names, expected_ann_names)) {
  stop(
    sprintf(
      "Joint expscore annotation names must be exactly %s; observed %s",
      paste(expected_ann_names, collapse = ", "),
      paste(joint_ann_names, collapse = ", ")
    ),
    call. = FALSE
  )
}

if (!identical(setdiff(names(joint_gannot_dt), "Gene"), joint_ann_names)) {
  stop("Joint gannot annotation names must match joint expscore annotation names", call. = FALSE)
}

# The joint SNP rows should still match the original per-cell-type skeleton.
if (!isTRUE(all.equal(reference_skeleton, joint_expscore_dt[, .(CHR, SNP, BP)], check.attributes = FALSE))) {
  stop("Joint expscore SNP skeleton must match the per-cell-type expscore SNP skeleton", call. = FALSE)
}

# `G` and `ave_h2cis` are one value per shared cis-heritability bin.
if (length(joint_G) != length(joint_ann_names)) {
  stop("Joint G vector length must match the number of joint annotation columns", call. = FALSE)
}

if (length(joint_ave_h2cis) != length(joint_ann_names)) {
  stop("Joint ave_h2cis vector length must match the number of joint annotation columns", call. = FALSE)
}

summary_dt <- data.table(
  metric = c(
    "group_label",
    "chr",
    "n_celltypes",
    "n_reference_snp_rows",
    "n_joint_expscore_rows",
    "n_joint_gannot_rows",
    "n_joint_hsq_rows",
    "n_joint_annotations",
    "merge_method"
  ),
  value = c(
    args$group_label,
    chr_num,
    length(celltypes),
    nrow(reference_skeleton),
    nrow(joint_expscore_dt),
    nrow(joint_gannot_dt),
    nrow(joint_hsq_dt),
    length(joint_ann_names),
    "official_meta_analyze_weights"
  )
)
fwrite(summary_dt, file = sprintf("%s.%s.summary.tsv", args$out_prefix, chr_num), sep = "\t", quote = FALSE)

message(sprintf(
  "Finished chr%s: validated official joint outputs with %d SNP rows, %d gene rows, and %d shared bins",
  chr_num,
  nrow(joint_expscore_dt),
  nrow(joint_gannot_dt),
  length(joint_ann_names)
))
