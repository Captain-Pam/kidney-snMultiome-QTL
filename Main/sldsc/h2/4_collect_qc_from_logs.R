#!/usr/bin/env Rscript

# Purpose:
#   Parse LDSC h2 merged-job logs and summarize model-stability QC metrics.
#
# Inputs:
#   --log_dir            Directory containing per-job logs
#   --manifest           Manifest TSV for metadata join
#   --out_file           Output gzipped TSV for QC metrics
#   --summary_md         Output markdown summary
#   --intercept_min      Lower bound for intercept warning
#   --intercept_max      Upper bound for intercept warning
#   --intercept_se_max   Upper bound for intercept SE warning
#   --mean_chi2_min      Lower bound for mean chi-square warning
#
# Outputs:
#   <out_file> with one row per job and QC flags
#   <summary_md> with pass/warn overview
#
# Rscript \
#     Main/sldsc/h2/4_collect_qc_from_logs.R \
#     --log_dir data/sldsc/h2/baselineLD_v2.2/logs \
#     --manifest data/sldsc/h2/baselineLD_v2.2/manifest/h2_jobs.tsv \
#     --out_file data/sldsc/h2/baselineLD_v2.2/summary/h2_qc_metrics.tsv.gz \
#     --summary_md data/sldsc/h2/baselineLD_v2.2/summary/h2_qc_summary.md

# Rscript \
#     Main/sldsc/h2/4_collect_qc_from_logs.R \
#     --log_dir data/sldsc/h2/baseline_v1.2/logs \
#     --manifest data/sldsc/h2/baseline_v1.2/manifest/h2_jobs.tsv \
#     --out_file data/sldsc/h2/baseline_v1.2/summary/h2_qc_metrics.tsv.gz \
#     --summary_md data/sldsc/h2/baseline_v1.2/summary/h2_qc_summary.md



suppressPackageStartupMessages({
  library(argparser)
  library(data.table)
})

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

write_tsv_gz <- function(dt, out_file) {
  dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
  con <- gzfile(out_file, open = "wt")
  on.exit(close(con), add = TRUE)
  write.table(dt, file = con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
}

extract_line <- function(lines, pattern) {
  idx <- grep(pattern, lines, perl = TRUE)
  if (length(idx) == 0) return(NA_character_)
  lines[idx[1]]
}

extract_num <- function(line, pattern, group = 2) {
  if (is.na(line)) return(NA_real_)
  m <- regexec(pattern, line, perl = TRUE)
  r <- regmatches(line, m)[[1]]
  if (length(r) < group) return(NA_real_)
  suppressWarnings(as.numeric(r[group]))
}

safe_flag_collapse <- function(flags) {
  if (length(flags) == 0) return("")
  paste(unique(flags), collapse = ";")
}

find_h2_log_file <- function(log_dir, job_id, out_prefix = NULL) {
  legacy_file <- ""
  if (nzchar(log_dir)) {
    legacy_file <- file.path(log_dir, sprintf("4_9_h2_merged_job%s.log", job_id))
    if (file.exists(legacy_file)) {
      return(legacy_file)
    }

    # Multi-GWAS array logs include trait and annotation labels after job_id.
    multi_pattern <- sprintf("^4_10_h2_multi_gwas_job%s_.*\\.log$", job_id)
    multi_hits <- list.files(log_dir, pattern = multi_pattern, full.names = TRUE)
    if (length(multi_hits) > 0L) {
      return(multi_hits[1])
    }
  }

  # ldsc.py writes its log beside the results as <out_prefix>.log, so runs
  # launched directly with 2_run_sldsc.sh carry no job id in the file name.
  # This is the last resort: the job-id names above keep priority, so the
  # layout of the reported analysis resolves exactly as before.
  if (!is.null(out_prefix) && nzchar(out_prefix)) {
    direct_file <- paste0(out_prefix, ".log")
    if (file.exists(direct_file)) {
      return(direct_file)
    }
    if (!nzchar(legacy_file)) {
      return(direct_file)
    }
  }

  legacy_file
}

script_path <- get_script_path()
script_dir <- dirname(script_path)
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = FALSE)

p <- arg_parser("Collect LDSC h2 QC metrics from logs")
p <- add_argument(
  p, "--log_dir",
  type = "character",
  default = "",
  help = "Directory with job-id-named h2 logs. Leave empty to read <h2_out_prefix>.log."
)
p <- add_argument(
  p, "--manifest",
  type = "character",
  default = "",
  help = "Manifest TSV for metadata join."
)
p <- add_argument(
  p, "--out_file",
  type = "character",
  default = "data/sldsc/h2/summary/h2_qc_metrics.tsv.gz",
  help = "Output gzipped QC table."
)
p <- add_argument(
  p, "--summary_md",
  type = "character",
  default = "data/sldsc/h2/summary/h2_qc_summary.md",
  help = "Output markdown summary."
)
p <- add_argument(p, "--intercept_min", type = "numeric", default = 0.8, help = "Intercept lower bound.")
p <- add_argument(p, "--intercept_max", type = "numeric", default = 1.1, help = "Intercept upper bound.")
p <- add_argument(p, "--intercept_se_max", type = "numeric", default = 0.1, help = "Intercept SE upper bound.")
p <- add_argument(p, "--mean_chi2_min", type = "numeric", default = 1.02, help = "Mean chi^2 lower bound.")
args <- parse_args(p)

if (nzchar(args$log_dir) && !dir.exists(args$log_dir)) {
  stop(sprintf("Log directory not found: %s", args$log_dir))
}
if (!nzchar(args$manifest) || !file.exists(args$manifest)) {
  stop(sprintf("Manifest not found: %s", args$manifest))
}

manifest <- fread(args$manifest)
required_manifest_cols <- c("job_id", "build", "window", "annotation_type", "cell_type", "h2_out_prefix")
missing_manifest_cols <- setdiff(required_manifest_cols, names(manifest))
if (length(missing_manifest_cols) > 0) {
  stop(sprintf("Manifest missing columns: %s", paste(missing_manifest_cols, collapse = ",")))
}

rows <- vector("list", nrow(manifest))

for (i in seq_len(nrow(manifest))) {
  m <- manifest[i]
  f <- find_h2_log_file(args$log_dir, m$job_id, m$h2_out_prefix)
  results_file <- paste0(m$h2_out_prefix, ".results")

  if (!file.exists(f)) {
    rows[[i]] <- data.table(
      job_id = m$job_id,
      log_file = f,
      results_file = results_file,
      h2 = NA_real_,
      h2_se = NA_real_,
      lambda_gc = NA_real_,
      mean_chi2 = NA_real_,
      intercept = NA_real_,
      intercept_se = NA_real_,
      ratio = NA_real_,
      ratio_se = NA_real_,
      ratio_raw = NA_character_,
      ratio_note = NA_character_,
      qc_flags = "WARN_missing_log",
      qc_status = "WARN",
      results_exists = file.exists(results_file)
    )
    next
  }

  lines <- readLines(f, warn = FALSE)

  h2_line <- extract_line(lines, "^Total Observed scale h2:")
  lambda_line <- extract_line(lines, "^Lambda GC:")
  mean_chi2_line <- extract_line(lines, "^Mean Chi\\^2:")
  intercept_line <- extract_line(lines, "^Intercept:")
  ratio_line <- extract_line(lines, "^Ratio")

  h2 <- extract_num(h2_line, "^Total Observed scale h2:\\s*([-+0-9.eE]+)\\s*\\(([-+0-9.eE]+)\\)", 2)
  h2_se <- extract_num(h2_line, "^Total Observed scale h2:\\s*([-+0-9.eE]+)\\s*\\(([-+0-9.eE]+)\\)", 3)
  lambda_gc <- extract_num(lambda_line, "^Lambda GC:\\s*([-+0-9.eE]+)", 2)
  mean_chi2 <- extract_num(mean_chi2_line, "^Mean Chi\\^2:\\s*([-+0-9.eE]+)", 2)
  intercept <- extract_num(intercept_line, "^Intercept:\\s*([-+0-9.eE]+)\\s*\\(([-+0-9.eE]+)\\)", 2)
  intercept_se <- extract_num(intercept_line, "^Intercept:\\s*([-+0-9.eE]+)\\s*\\(([-+0-9.eE]+)\\)", 3)

  ratio_raw <- ratio_line
  ratio_value <- NA_real_
  ratio_se <- NA_real_
  ratio_note <- ""

  if (!is.na(ratio_line)) {
    if (grepl("^Ratio\\s*<\\s*0", ratio_line)) {
      ratio_note <- ratio_line
    } else if (grepl("^Ratio\\s*:", ratio_line)) {
      ratio_value <- extract_num(ratio_line, "^Ratio:\\s*([-+0-9.eE]+)\\s*\\(([-+0-9.eE]+)\\)", 2)
      ratio_se <- extract_num(ratio_line, "^Ratio:\\s*([-+0-9.eE]+)\\s*\\(([-+0-9.eE]+)\\)", 3)
      if (is.na(ratio_value) && grepl("NA", ratio_line)) {
        ratio_note <- ratio_line
      }
    }
  }

  flags <- character(0)

  key_missing <- any(is.na(c(h2, h2_se, lambda_gc, mean_chi2, intercept, intercept_se)))
  if (key_missing) {
    flags <- c(flags, "WARN_missing_metric")
  }

  if (!is.na(intercept) && (intercept < args$intercept_min || intercept > args$intercept_max)) {
    flags <- c(flags, "WARN_intercept")
  }
  if (!is.na(intercept_se) && intercept_se > args$intercept_se_max) {
    flags <- c(flags, "WARN_intercept_se")
  }
  if (!is.na(mean_chi2) && mean_chi2 < args$mean_chi2_min) {
    flags <- c(flags, "WARN_low_signal")
  }
  if (!is.na(h2) && !is.na(h2_se) && (h2 <= 0 || h2_se <= 0)) {
    flags <- c(flags, "WARN_h2_invalid")
  }

  qc_flags <- safe_flag_collapse(flags)
  qc_status <- ifelse(nchar(qc_flags) == 0, "PASS", "WARN")

  rows[[i]] <- data.table(
    job_id = m$job_id,
    log_file = f,
    results_file = results_file,
    h2 = h2,
    h2_se = h2_se,
    lambda_gc = lambda_gc,
    mean_chi2 = mean_chi2,
    intercept = intercept,
    intercept_se = intercept_se,
    ratio = ratio_value,
    ratio_se = ratio_se,
    ratio_raw = ratio_raw,
    ratio_note = ratio_note,
    qc_flags = qc_flags,
    qc_status = qc_status,
    results_exists = file.exists(results_file)
  )
}

qc <- rbindlist(rows, use.names = TRUE, fill = TRUE)
setorder(qc, job_id)

qc <- merge(
  manifest,
  qc,
  by = "job_id",
  all.x = TRUE,
  sort = TRUE
)

qc[is.na(results_exists), results_exists := FALSE]
qc[results_exists == FALSE, qc_flags := fifelse(
  !is.na(qc_flags) & nzchar(qc_flags),
  paste(qc_flags, "WARN_missing_results", sep = ";"),
  "WARN_missing_results"
)]
qc[results_exists == FALSE, qc_status := "WARN"]

write_tsv_gz(qc, args$out_file)

# Markdown summary
summary_lines <- c(
  "# H2 Model QC Summary (hg19/w0)",
  "",
  sprintf("- Generated at: %s", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  sprintf("- Input logs: %d", nrow(qc)),
  sprintf("- Missing logs: %d", sum(grepl("WARN_missing_log", qc$qc_flags, fixed = TRUE), na.rm = TRUE)),
  sprintf("- Missing results: %d", sum(!qc$results_exists, na.rm = TRUE)),
  sprintf("- PASS: %d", sum(qc$qc_status == "PASS", na.rm = TRUE)),
  sprintf("- WARN: %d", sum(qc$qc_status == "WARN", na.rm = TRUE)),
  sprintf("- Ratio < 0 notes: %d", sum(grepl("^Ratio\\s*<\\s*0", qc$ratio_note), na.rm = TRUE)),
  "",
  "## WARN Flag Counts"
)

flag_pool <- qc$qc_flags[nzchar(qc$qc_flags)]
if (length(flag_pool) == 0) {
  summary_lines <- c(summary_lines, "- None")
} else {
  split_flags <- unlist(strsplit(flag_pool, ";", fixed = TRUE), use.names = FALSE)
  tab <- sort(table(split_flags), decreasing = TRUE)
  for (nm in names(tab)) {
    summary_lines <- c(summary_lines, sprintf("- %s: %d", nm, tab[[nm]]))
  }
}

summary_lines <- c(summary_lines, "", "## WARN Counts by Annotation Type")
if (!"annotation_type" %in% names(qc)) {
  summary_lines <- c(summary_lines, "- annotation_type not available")
} else {
  warn_by_type <- qc[, .(warn_n = sum(qc_status == "WARN", na.rm = TRUE), total_n = .N), by = annotation_type]
  setorder(warn_by_type, annotation_type)
  for (i in seq_len(nrow(warn_by_type))) {
    summary_lines <- c(
      summary_lines,
      sprintf("- %s: %d/%d WARN", warn_by_type$annotation_type[i], warn_by_type$warn_n[i], warn_by_type$total_n[i])
    )
  }
}


dir.create(dirname(args$summary_md), recursive = TRUE, showWarnings = FALSE)
writeLines(summary_lines, con = args$summary_md)

cat(sprintf("Wrote %d rows to %s\n", nrow(qc), args$out_file))
cat(sprintf("Wrote summary to %s\n", args$summary_md))
