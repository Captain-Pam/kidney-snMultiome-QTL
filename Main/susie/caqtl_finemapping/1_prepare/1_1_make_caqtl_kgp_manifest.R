#!/usr/bin/env Rscript
# Purpose:
# Build the full caPeak-celltype case manifest for the caQTL 1KGP hg38 LD
# SuSiE workflow.
#
# Input:
# 1. Headered *_full_caPeaks_FDR0.1.tsv files for one or more cell types.
#
# Output:
# 1. RESULT_ROOT/2_data/full_cases.tsv.
#
# Example:
# Rscript 1_1_make_caqtl_kgp_manifest.R \
#   --result-root /path/to/data/caqtl_susie_1kgp_hg38 \
#   --max-cases 5

suppressPackageStartupMessages({
    library(argparser)
    library(data.table)
})

get_script_dir <- function() {
    args <- commandArgs(trailingOnly = FALSE)
    file_arg <- grep("^--file=", args, value = TRUE)
    if (length(file_arg) == 0L) {
        return(normalizePath(getwd()))
    }
    normalizePath(dirname(sub("^--file=", "", file_arg[1])))
}

script_dir <- get_script_dir()
module_root <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
source(file.path(module_root, "0_shared", "0_1_caqtl_kgp_helpers.R"))
source(file.path(module_root, "0_shared", "0_2_caqtl_input_helpers.R"))

default_result_root <- Sys.getenv("CAQTL_SUSIE_DIR", unset = "data/caqtl_susie_1kgp_hg38")
default_caqtl_template <- "data/caqtl/%s_full_caPeaks_FDR0.1.tsv"
default_celltypes <- c(
    "CNT_CD_PC", "DCT", "DTL_ATL", "EC", "IC", "Immune",
    "PEC", "PTS", "injPT", "Podocyte", "Stromal", "TAL"
)

parser <- arg_parser("Build caQTL 1KGP full case manifest.")
parser <- add_argument(parser, "--result-root", default = default_result_root,
                       help = "Result root for the caQTL 1KGP SuSiE workflow.")
parser <- add_argument(parser, "--celltypes", default = paste(default_celltypes, collapse = ","),
                       help = "Comma-separated cell type list.")
parser <- add_argument(parser, "--caqtl-template", default = default_caqtl_template,
                       help = "Template for *_full_caPeaks_FDR0.1.tsv files.")
parser <- add_argument(parser, "--max-cases", type = "integer", default = NA,
                       help = "Optional maximum number of cases for smoke tests.")
args <- parse_args(parser)

celltypes <- trimws(strsplit(args$celltypes, ",", fixed = TRUE)[[1]])
celltypes <- celltypes[nzchar(celltypes)]
if (length(celltypes) == 0L) {
    stop("No cell types provided.")
}

build_celltype_cases <- function(celltype) {
    caqtl_file <- sprintf(args$caqtl_template, celltype)
    if (!file.exists(caqtl_file)) {
        stop(sprintf("caQTL file not found for %s: %s", celltype, caqtl_file))
    }
    message(sprintf("[manifest celltype] %s", celltype))
    dt <- read_caqtl_results(caqtl_file)
    dt[, Convergence_status := suppressWarnings(as.integer(Convergence_status))]
    dt[, rs_ID := as.character(rs_ID)]
    dt[, Feature_ID := as.character(Feature_ID)]
    stats <- dt[Convergence_status == 0, .(
        association_rows = .N,
        raw_snps = uniqueN(rs_ID),
        min_q_val = suppressWarnings(min(as.numeric(q_val), na.rm = TRUE))
    ), by = Feature_ID]
    stats[!is.finite(min_q_val), min_q_val := NA_real_]
    all_peaks <- data.table(Feature_ID = sort(unique(dt$Feature_ID)))
    stats <- merge(all_peaks, stats, by = "Feature_ID", all.x = TRUE, sort = FALSE)
    stats[is.na(association_rows), `:=`(association_rows = 0L, raw_snps = 0L)]
    stats[, `:=`(
        celltype = celltype,
        peak_id = Feature_ID,
        case_id = caqtl_kgp_safe_case_id(celltype, Feature_ID),
        caqtl_file = caqtl_file
    )]

    stats
}

cases <- rbindlist(lapply(celltypes, build_celltype_cases), fill = TRUE)
setorder(cases, celltype, peak_id)
cases[, case_index := seq_len(.N)]
if (!is.na(args$max_cases)) {
    if (args$max_cases < 1L) {
        stop("--max-cases must be >= 1 when provided.")
    }
    cases <- cases[seq_len(min(.N, args$max_cases))]
    cases[, case_index := seq_len(.N)]
}

data_dir <- file.path(args$result_root, "2_data")
doc_dir <- file.path(args$result_root, "9_doc")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(doc_dir, recursive = TRUE, showWarnings = FALSE)
out_file <- file.path(data_dir, "full_cases.tsv")
fwrite(cases, out_file, sep = "\t")

run_doc <- file.path(doc_dir, "1_caqtl_kgp_manifest_run.md")
cmd_args <- commandArgs(trailingOnly = FALSE)
script_file <- sub("^--file=", "", grep("^--file=", cmd_args, value = TRUE)[1])
if (is.na(script_file)) {
    script_file <- "1_1_make_caqtl_kgp_manifest.R"
}
writeLines(c(
    "# caQTL 1KGP Manifest Run",
    "",
    sprintf("- Date: %s", format(Sys.time(), "%F %T")),
    sprintf("- Code: %s", normalizePath(script_file, mustWork = FALSE)),
    sprintf("- Result root: %s", args$result_root),
    sprintf("- Cell types: %s", paste(celltypes, collapse = ", ")),
    sprintf("- max_cases: %s", ifelse(is.na(args$max_cases), "NA", as.character(args$max_cases))),
    sprintf("- Cases written: %d", nrow(cases)),
    sprintf("- Output: %s", out_file)
), run_doc)

message(sprintf("[cases] %d", nrow(cases)))
message(sprintf("[out] %s", out_file))
