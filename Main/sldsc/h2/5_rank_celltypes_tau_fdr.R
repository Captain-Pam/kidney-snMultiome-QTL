#!/usr/bin/env Rscript

# Purpose:
#   Rank critical cell types from custom S-LDSC rows using the LDSC
#   coefficient/tau P value. This is intended for baseline v1.2-style
#   critical cell type summaries after step 4_11 has extracted custom rows.
#
# Inputs:
#   --in_file   Custom-row summary TSV/TSV.GZ from step 4_11
#   --out_file  Output ranked TSV/TSV.GZ
#
# Outputs:
#   A ranked table with tau P, annotation-type FDR, global FDR, and ranks.
#
# Rscript \
#     Main/sldsc/h2/5_rank_celltypes_tau_fdr.R \
#     --in_file data/sldsc/h2/baseline_v1.2/summary/h2_custom_rows.tsv.gz \
#     --out_file data/sldsc/h2/baseline_v1.2/summary/tau_p_celltype_rank.tsv.gz

suppressPackageStartupMessages({
  library(argparser)
  library(data.table)
})

write_table <- function(dt, out_file) {
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  if (grepl("\\.gz$", out_file)) {
    con <- gzfile(out_file, open = "wt")
    on.exit(close(con), add = TRUE)
    write.table(dt, file = con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
  } else {
    fwrite(dt, out_file, sep = "\t", quote = FALSE)
  }
}

get_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg) > 0L) {
    return(normalizePath(sub("^--file=", "", file_arg[1]), winslash = "/", mustWork = FALSE))
  }
  ofile <- sys.frames()[[1]]$ofile
  if (!is.null(ofile)) {
    return(normalizePath(ofile, winslash = "/", mustWork = FALSE))
  }
  normalizePath(".", winslash = "/", mustWork = FALSE)
}

script_path <- get_script_path()
script_dir <- dirname(script_path)
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = FALSE)

p <- arg_parser("Rank critical cell types by LDSC tau P value")
p <- add_argument(
  p, "--in_file",
  type = "character",
  default = "data/sldsc/h2/summary/h2_custom_rows.tsv.gz",
  help = "Input custom-row summary from step 4_11."
)
p <- add_argument(
  p, "--out_file",
  type = "character",
  default = "data/sldsc/h2/summary/tau_p_celltype_rank.tsv.gz",
  help = "Output ranked TSV or TSV.GZ."
)
args <- parse_args(p)

if (!file.exists(args$in_file)) {
  stop(sprintf("Input custom-row summary not found: %s", args$in_file))
}

dt <- fread(args$in_file)
required_cols <- c(
  "job_id", "build", "window", "annotation_type", "cell_type",
  "Coefficient", "Coefficient_std_error", "Coefficient_z-score", "P"
)
missing_cols <- setdiff(required_cols, names(dt))
if (length(missing_cols) > 0L) {
  stop(sprintf("Input summary missing required columns: %s", paste(missing_cols, collapse = ",")))
}

# Coerce tau statistics explicitly because some LDSC outputs may be read as
# character when NA or non-standard values are present.
num_cols <- c("Coefficient", "Coefficient_std_error", "Coefficient_z-score", "P")
for (cn in num_cols) {
  dt[, (cn) := suppressWarnings(as.numeric(get(cn)))]
}

dt[, tau_p := P]
dt[, tau_fdr_by_annotation_type := p.adjust(tau_p, method = "fdr"), by = annotation_type]
dt[, tau_fdr_global := p.adjust(tau_p, method = "fdr")]
dt[, tau_rank_by_annotation_type := frank(tau_p, ties.method = "min", na.last = "keep"), by = annotation_type]
dt[, tau_rank_global := frank(tau_p, ties.method = "min", na.last = "keep")]

setorder(dt, tau_p, annotation_type, cell_type)

priority_cols <- c(
  "job_id", "build", "window", "annotation_type", "cell_type", "Category",
  "Coefficient", "Coefficient_std_error", "Coefficient_z-score", "P", "tau_p",
  "tau_fdr_by_annotation_type", "tau_fdr_global",
  "tau_rank_by_annotation_type", "tau_rank_global"
)
existing_priority <- intersect(priority_cols, names(dt))
other_cols <- setdiff(names(dt), existing_priority)
setcolorder(dt, c(existing_priority, other_cols))

write_table(dt, args$out_file)
cat(sprintf("Wrote %d ranked rows to %s\n", nrow(dt), args$out_file))
