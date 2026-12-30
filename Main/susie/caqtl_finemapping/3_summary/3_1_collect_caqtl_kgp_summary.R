#!/usr/bin/env Rscript
# Purpose:
# Collect caQTL 1KGP hg38 LD SuSiE per-case summaries and export the final
# summary tables.
#
# Input:
# 1. RESULT_ROOT/2_data/prepared_cases.tsv.
# 2. RESULT_ROOT/4_summary/case_summaries/*.tsv.
# 3. Per-case res_susie.csv outputs when available.
#
# Output:
# 1. Final caQTL 1KGP summary tables under RESULT_ROOT/4_summary.
# 2. Result markdown under RESULT_ROOT/9_doc.
#
# Example:
# Rscript 3_1_collect_caqtl_kgp_summary.R \
#   --result-root /path/to/data/caqtl_susie_1kgp_hg38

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
default_result_root <- Sys.getenv("CAQTL_SUSIE_DIR", unset = "data/caqtl_susie_1kgp_hg38")

parser <- arg_parser("Collect caQTL 1KGP SuSiE summaries.")
parser <- add_argument(parser, "--result-root", default = default_result_root,
                       help = "caQTL 1KGP SuSiE result root.")
args <- parse_args(parser)

summary_root <- file.path(args$result_root, "4_summary")
case_summary_dir <- file.path(summary_root, "case_summaries")
prepared_file <- file.path(args$result_root, "2_data", "prepared_cases.tsv")
if (!file.exists(prepared_file)) {
    stop(sprintf("Prepared cases file not found: %s", prepared_file))
}
dir.create(summary_root, recursive = TRUE, showWarnings = FALSE)

prepared <- fread(prepared_file)
case_files <- Sys.glob(file.path(case_summary_dir, "*.tsv"))
if (length(case_files) > 0L) {
    case_summary <- rbindlist(lapply(case_files, fread), fill = TRUE)
    shared_cols <- setdiff(intersect(names(prepared), names(case_summary)), "case_id")
    if (length(shared_cols) > 0L) {
        case_summary[, (shared_cols) := NULL]
    }
    summary_dt <- merge(prepared, case_summary, by = "case_id", all.x = TRUE, sort = FALSE)
} else {
    summary_dt <- copy(prepared)
    summary_dt[, `:=`(
        kgp_status = NA_character_,
        message = NA_character_,
        fail_reason = NA_character_,
        kgp_cs = NA_integer_
    )]
}
if (!"fail_reason" %in% names(summary_dt)) {
    summary_dt[, fail_reason := NA_character_]
}
summary_dt[is.na(kgp_status), `:=`(
    kgp_status = fifelse(status == "prepared", "missing_case_summary", status),
    message = fifelse(status == "prepared", "No per-case summary file found.", "Case was not prepared."),
    kgp_cs = fifelse(is.na(kgp_cs), 0L, kgp_cs)
)]
setorder(summary_dt, case_index)
summary_dt[, `:=`(
    low_snp_lt10 = !is.na(finemap_snps) & finemap_snps < 10,
    low_snp_lt20 = !is.na(finemap_snps) & finemap_snps < 20,
    low_snp_lt30 = !is.na(finemap_snps) & finemap_snps < 30,
    kept_snp_lt10 = !is.na(kept_snps) & kept_snps < 10,
    kept_snp_lt20 = !is.na(kept_snps) & kept_snps < 20,
    kept_snp_lt30 = !is.na(kept_snps) & kept_snps < 30
)]

read_res_for_case <- function(row) {
    outdir <- as.character(row$output_dir)
    if (is.na(outdir) || !nzchar(outdir)) {
        return(NULL)
    }
    res_file <- file.path(outdir, "res_susie.csv")
    if (!file.exists(res_file)) {
        return(NULL)
    }
    res <- fread(res_file, select = c("variant_id", "kgp_variant_id", "variable_prob", "cs"))
    if (nrow(res) == 0L) {
        return(NULL)
    }
    res[, `:=`(
        case_id = row$case_id,
        celltype = row$celltype,
        peak_id = row$peak_id
    )]
    res[, .(case_id, celltype, peak_id, variant_id, kgp_variant_id, variable_prob, cs)]
}

message("[collect] Reading per-case PIP outputs")
res_list <- lapply(seq_len(nrow(summary_dt)), function(i) {
    read_res_for_case(summary_dt[i])
})
pip_dt <- rbindlist(res_list, fill = TRUE)

if (nrow(pip_dt) > 0L) {
    pip_case_counts <- pip_dt[, .(
        pip_gt_0_5_rows = sum(variable_prob > 0.5, na.rm = TRUE),
        pip_gt_0_5_unique_snps = uniqueN(variant_id[variable_prob > 0.5]),
        max_pip_from_res = max(variable_prob, na.rm = TRUE)
    ), by = case_id]
} else {
    pip_case_counts <- data.table(
        case_id = character(),
        pip_gt_0_5_rows = integer(),
        pip_gt_0_5_unique_snps = integer(),
        max_pip_from_res = numeric()
    )
}
summary_dt <- merge(summary_dt, pip_case_counts, by = "case_id", all.x = TRUE, sort = FALSE)
summary_dt[is.na(pip_gt_0_5_rows), `:=`(
    pip_gt_0_5_rows = 0L,
    pip_gt_0_5_unique_snps = 0L
)]
setorder(summary_dt, case_index)

status_counts <- summary_dt[, .(
    cases = .N,
    total_cs = sum(kgp_cs, na.rm = TRUE),
    median_max_pip = median(kgp_max_pip, na.rm = TRUE),
    cases_pip_gt_0_5 = sum(kgp_max_pip > 0.5, na.rm = TRUE),
    pip_gt_0_5_rows = sum(pip_gt_0_5_rows, na.rm = TRUE),
    pip_gt_0_5_unique_case_snps = sum(pip_gt_0_5_unique_snps, na.rm = TRUE)
), by = kgp_status][order(-cases)]

# Which causes the failures were, so the breakdown does not have to be read out
# of the free-text message.
fail_reason_counts <- summary_dt[
    kgp_status == "susie_failed", .(cases = .N), by = fail_reason
][order(-cases)]

pip_gt_0_5_counts <- summary_dt[, .(
    cases = .N,
    cases_with_max_pip_gt_0_5 = sum(kgp_max_pip > 0.5, na.rm = TRUE),
    pip_gt_0_5_rows = sum(pip_gt_0_5_rows, na.rm = TRUE),
    pip_gt_0_5_unique_case_snps = sum(pip_gt_0_5_unique_snps, na.rm = TRUE)
), by = celltype][order(celltype)]

thresholds <- c(0.01, 0.05, 0.1, 0.2, 0.5, 0.8)
threshold_rows <- list()
for (thr in thresholds) {
    if (nrow(pip_dt) == 0L) {
        threshold_rows[[length(threshold_rows) + 1L]] <- data.table(
            threshold = thr, scope = c("all", "in_cs"),
            snp_event_rows = 0L, unique_snps = 0L, unique_peaks = 0L, cases = 0L
        )
        next
    }
    all_set <- pip_dt[variable_prob > thr]
    cs_set <- pip_dt[variable_prob > thr & cs != -1]
    threshold_rows[[length(threshold_rows) + 1L]] <- rbindlist(list(
        data.table(
            threshold = thr,
            scope = "all",
            snp_event_rows = nrow(all_set),
            unique_snps = uniqueN(all_set$variant_id),
            unique_peaks = uniqueN(all_set$peak_id),
            cases = uniqueN(all_set$case_id)
        ),
        data.table(
            threshold = thr,
            scope = "in_cs",
            snp_event_rows = nrow(cs_set),
            unique_snps = uniqueN(cs_set$variant_id),
            unique_peaks = uniqueN(cs_set$peak_id),
            cases = uniqueN(cs_set$case_id)
        )
    ))
}
pip_threshold_sensitivity <- rbindlist(threshold_rows, fill = TRUE)

failed <- summary_dt[!kgp_status %chin% c("ran", "ran_no_cs"), .(
    case_id, case_index, celltype, peak_id, kgp_status, fail_reason, message,
    raw_snps, matched_bim_snps, kept_snps, susie_input_snps, finemap_snps
)]

fwrite(summary_dt, file.path(summary_root, "caqtl_kgp_hg38_susie_summary.tsv"), sep = "\t")
fwrite(status_counts, file.path(summary_root, "caqtl_kgp_hg38_status_counts.tsv"), sep = "\t")
fwrite(fail_reason_counts, file.path(summary_root, "caqtl_kgp_hg38_fail_reason_counts.tsv"), sep = "\t")
fwrite(pip_gt_0_5_counts, file.path(summary_root, "caqtl_kgp_hg38_pip_gt_0_5_counts.tsv"), sep = "\t")
fwrite(pip_threshold_sensitivity, file.path(summary_root, "caqtl_kgp_hg38_pip_threshold_sensitivity.tsv"), sep = "\t")
fwrite(failed, file.path(summary_root, "caqtl_kgp_failed_cases.tsv"), sep = "\t")

doc_dir <- file.path(args$result_root, "9_doc")
dir.create(doc_dir, recursive = TRUE, showWarnings = FALSE)
result_doc <- file.path(doc_dir, "5_caqtl_kgp_full_result.md")
writeLines(c(
    "# caQTL 1KGP hg38 Full SuSiE Result",
    "",
    sprintf("- Date: %s", format(Sys.time(), "%F %T")),
    sprintf("- Result root: %s", args$result_root),
    sprintf("- Total cases in summary: %d", nrow(summary_dt)),
    sprintf("- CS-positive cases: %d", summary_dt[kgp_cs > 0, .N]),
    sprintf("- Total CS: %d", summary_dt[, sum(kgp_cs, na.rm = TRUE)]),
    sprintf("- PIP > 0.5 SNP-event rows: %d", ifelse(nrow(pip_dt) > 0L, pip_dt[variable_prob > 0.5, .N], 0L)),
    sprintf("- PIP > 0.5 unique SNPs: %d", ifelse(nrow(pip_dt) > 0L, uniqueN(pip_dt[variable_prob > 0.5, variant_id]), 0L)),
    "",
    "## Output Tables",
    "",
    "- `4_summary/caqtl_kgp_hg38_susie_summary.tsv`: full per-case summary.",
    "- `4_summary/caqtl_kgp_hg38_status_counts.tsv`: status counts.",
    "- `4_summary/caqtl_kgp_hg38_fail_reason_counts.tsv`: susie_failed cases by cause.",
    "- `4_summary/caqtl_kgp_hg38_pip_gt_0_5_counts.tsv`: celltype-level PIP > 0.5 counts.",
    "- `4_summary/caqtl_kgp_hg38_pip_threshold_sensitivity.tsv`: PIP cutoff sensitivity.",
    "- `4_summary/caqtl_kgp_failed_cases.tsv`: non-ran/non-ran_no_cs cases.",
    "",
    "## Key Field Notes",
    "",
    "- `fail_reason`: cause of a `susie_failed` case, one of `not_converged`, `prior_variance_too_large`, `single_snp` or `other`; NA for every other status.",
    "- `effect_allele`: the allele `slope` refers to, which is the alternative allele.",
    "- `raw_snps`: converged caQTL SNPs per peak before 1KGP matching.",
    "- `matched_bim_snps`: SNPs found in the 1KGP hg38 BIM by `chr:pos`.",
    "- `kept_snps`: SNPs retained after allele harmonization.",
    "- `susie_input_snps`: SNPs loaded from PLINK raw genotype and aligned to caQTL rows before kriging outlier filtering.",
    "- `finemap_snps`: final SNP count used by SuSiE after outlier filtering.",
    "- `flip_beta_for_audit`: audit-only allele direction flag; beta is not flipped in this workflow because PLINK dosage is forced to caQTL A1.",
    "- `pdf_written`: TRUE only when a `susie.pdf` was generated under the configured plot policy."
), result_doc)

message(sprintf("[summary] %s", file.path(summary_root, "caqtl_kgp_hg38_susie_summary.tsv")))
message(sprintf("[doc] %s", result_doc))
