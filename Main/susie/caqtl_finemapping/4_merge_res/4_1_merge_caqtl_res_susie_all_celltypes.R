#!/usr/bin/env Rscript
# Purpose:
# Merge all 1KGP hg38 caQTL res_susie.csv files across cell types into one
# gzipped TSV table and export source/QC summary tables.
#
# Input:
# 1. RESULT_ROOT/3_outputs/<celltype>/<peak>/res_susie.csv
#
# Output:
# 1. RESULT_ROOT/4_summary/caqtl_kgp_hg38_res_susie_merged_all_celltypes.tsv.gz
# 2. RESULT_ROOT/4_summary/caqtl_kgp_hg38_res_susie_merged_by_celltype.tsv
# 3. RESULT_ROOT/4_summary/caqtl_kgp_hg38_res_susie_merged_source_files.tsv
#
# Example:
# Rscript \
#   4_1_merge_caqtl_res_susie_all_celltypes.R

suppressPackageStartupMessages({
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

resolve_single_value <- function(x, fallback) {
    vals <- unique(na.omit(as.character(x)))
    if (length(vals) == 1L) {
        return(vals[[1]])
    }
    fallback
}

script_dir <- get_script_dir()
module_root <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)
result_root <- Sys.getenv("CAQTL_SUSIE_DIR", unset = "data/caqtl_susie_1kgp_hg38")
outputs_root <- file.path(result_root, "3_outputs")
summary_root <- file.path(result_root, "4_summary")

dir.create(summary_root, recursive = TRUE, showWarnings = FALSE)

merged_tsv <- file.path(summary_root, "caqtl_kgp_hg38_res_susie_merged_all_celltypes.tsv")
merged_gz <- paste0(merged_tsv, ".gz")
source_file <- file.path(summary_root, "caqtl_kgp_hg38_res_susie_merged_source_files.tsv")
by_celltype_file <- file.path(summary_root, "caqtl_kgp_hg38_res_susie_merged_by_celltype.tsv")

res_files <- Sys.glob(file.path(outputs_root, "*", "*", "res_susie.csv"))
if (length(res_files) == 0L) {
    stop(sprintf("No res_susie.csv files found under: %s", outputs_root))
}

meta <- data.table(
    source_file = normalizePath(res_files),
    case_dir = dirname(normalizePath(res_files))
)
meta[, celltype := basename(dirname(case_dir))]
meta[, case_name := basename(case_dir)]
meta[, case_dir := NULL]
setorder(meta, celltype, case_name, source_file)

if (file.exists(merged_tsv)) {
    file.remove(merged_tsv)
}
if (file.exists(merged_gz)) {
    file.remove(merged_gz)
}

header_written <- FALSE
source_records <- vector("list", length = nrow(meta))
record_index <- 0L

for (celltype_name in unique(meta$celltype)) {
    celltype_meta <- meta[celltype == celltype_name]
    message(sprintf("[merge] caQTL celltype %s (%d files)", celltype_name, nrow(celltype_meta)))
    for (i in seq_len(nrow(celltype_meta))) {
        dt <- fread(celltype_meta$source_file[[i]])
        peak_id_value <- resolve_single_value(dt$peak_id, celltype_meta$case_name[[i]])
        case_id_value <- sprintf("%s__%s", celltype_name, peak_id_value)
        if (!("celltype" %in% names(dt))) {
            dt[, celltype := celltype_name]
        }
        dt[, `:=`(
            case_id = case_id_value,
            source_file = celltype_meta$source_file[[i]]
        )]
        setcolorder(
            dt,
            c("celltype", "case_id", "source_file",
              setdiff(names(dt), c("celltype", "case_id", "source_file")))
        )
        fwrite(
            dt,
            file = merged_tsv,
            sep = "\t",
            append = header_written,
            col.names = !header_written
        )
        header_written <- TRUE

        record_index <- record_index + 1L
        source_records[[record_index]] <- data.table(
            celltype = celltype_name,
            case_id = case_id_value,
            peak_id = peak_id_value,
            source_file = celltype_meta$source_file[[i]],
            rows = nrow(dt)
        )
    }
}

if (!header_written) {
    stop("Merged file was not written.")
}

source_dt <- rbindlist(source_records, fill = TRUE)
by_celltype_dt <- source_dt[, .(
    cases = .N,
    rows = sum(rows)
), by = celltype][order(celltype)]

fwrite(source_dt, file = source_file, sep = "\t")
fwrite(by_celltype_dt, file = by_celltype_file, sep = "\t")

gzip_status <- system2("gzip", c("-f", merged_tsv))
if (!identical(gzip_status, 0L)) {
    stop("gzip failed for merged caQTL output.")
}

message(sprintf("[out] %s", merged_gz))
message(sprintf("[out] %s", by_celltype_file))
message(sprintf("[out] %s", source_file))
