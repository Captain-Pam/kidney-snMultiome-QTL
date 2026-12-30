#!/usr/bin/env Rscript
# Purpose:
# Provide helper functions for preparing caQTL SuSiE inputs from RASQUAL
# result tables, a project-level sample summary, and counts matrices.
#
# Input:
# 1. One caQTL summary CSV with per-cell-type sample counts.
# 2. One RASQUAL result table for one cell type.
# 3. One counts.mtx.peak501.txt file for one cell type.
#
# Output:
# 1. Cell-type-specific sample size (N).
# 2. Peak-level metadata with sdY derived from counts.mtx.peak501.txt.
# 3. Per-peak SNP summary statistics formatted for downstream harmonization.
#
# Example:
# source("0_2_caqtl_input_helpers.R")
# dt <- read_caqtl_results(caqtl_file)
# N <- get_caqtl_sample_size(summary_file, "injPT")
# sd_map <- read_peak_sd_map(counts_file, c("chr1-975957-976459"))
# peak_dt <- prepare_caqtl_peak_table(dt[Feature_ID == "chr1-975957-976459"], N)

suppressPackageStartupMessages({
    library(data.table)
})

read_caqtl_results <- function(path) {
    dt <- fread(path)
    required_cols <- c(
        "Feature_ID", "rs_ID", "Chromosome", "SNP_position", "Ref_allele",
        "Alt_allele", "Allele_frequency", "Chi-square_statistic",
        "Effect_size", "Convergence_status"
    )
    missing_cols <- setdiff(required_cols, names(dt))
    if (length(missing_cols) > 0) {
        stop(sprintf(
            paste(
                "caQTL input must be a headered *_full_caPeaks_FDR0.1.tsv table.",
                "Missing required columns: %s"
            ),
            paste(missing_cols, collapse = ", ")
        ))
    }
    dt
}

parse_peak_feature_id <- function(feature_id) {
    parts <- tstrsplit(as.character(feature_id), "-", fixed = TRUE)
    data.table(
        peak_chr = parts[[1]],
        peak_start = as.integer(parts[[2]]),
        peak_end = as.integer(parts[[3]])
    )
}

get_caqtl_sample_size <- function(summary_file, celltype) {
    dt <- fread(summary_file)
    if (!all(c("cell_type", "samples") %in% names(dt))) {
        stop("caqtl_summary.csv must contain cell_type and samples columns.")
    }
    vals <- unique(dt[cell_type == celltype, as.numeric(samples)])
    vals <- vals[is.finite(vals)]
    if (length(vals) == 0) {
        stop(sprintf("No sample size found for cell type: %s", celltype))
    }
    if (length(vals) > 1) {
        stop(sprintf("Multiple sample sizes found for cell type: %s", celltype))
    }
    vals[[1]]
}

count_peak_raw_snps <- function(dt_peak) {
    dt <- as.data.table(copy(dt_peak))
    required_cols <- c("rs_ID", "Convergence_status")
    missing_cols <- setdiff(required_cols, names(dt))
    if (length(missing_cols) > 0) {
        stop(sprintf("Missing required caQTL columns: %s", paste(missing_cols, collapse = ", ")))
    }

    dt[, Convergence_status := suppressWarnings(as.integer(Convergence_status))]
    dt <- dt[Convergence_status == 0]
    if (nrow(dt) == 0) {
        return(0L)
    }

    as.integer(uniqueN(as.character(dt$rs_ID)))
}

read_peak_sd_map <- function(counts_file, peak_ids) {
    peak_ids <- unique(as.character(peak_ids))
    peak_ids <- peak_ids[!is.na(peak_ids) & nzchar(peak_ids)]
    if (length(peak_ids) == 0) {
        return(setNames(numeric(0), character(0)))
    }

    peak_file <- tempfile(pattern = "caqtl_peak_ids_", fileext = ".txt")
    on.exit(unlink(peak_file, force = TRUE), add = TRUE)
    fwrite(data.table(peak_id = peak_ids), peak_file, col.names = FALSE, sep = "\t")

    awk_cmd <- sprintf(
        "awk 'NR==FNR{keep[$1]=1; next} ($1 in keep)' %s %s",
        shQuote(peak_file),
        shQuote(counts_file)
    )
    dt <- fread(cmd = awk_cmd, header = FALSE, sep = "\t", showProgress = FALSE)
    if (nrow(dt) == 0) {
        out <- rep(NA_real_, length(peak_ids))
        names(out) <- peak_ids
        return(out)
    }

    feature_id <- dt[[1]]
    value_dt <- dt[, -1, with = FALSE]
    value_mat <- as.matrix(value_dt)
    storage.mode(value_mat) <- "numeric"
    sd_vec <- apply(value_mat, 1, sd)
    names(sd_vec) <- feature_id

    out <- sd_vec[peak_ids]
    names(out) <- peak_ids
    out
}

prepare_caqtl_peak_table <- function(dt_peak, sample_size) {
    dt <- as.data.table(copy(dt_peak))
    required_cols <- c(
        "Feature_ID", "rs_ID", "Chromosome", "SNP_position", "Ref_allele",
        "Alt_allele", "Allele_frequency", "Chi-square_statistic",
        "Effect_size", "Convergence_status"
    )
    missing_cols <- setdiff(required_cols, names(dt))
    if (length(missing_cols) > 0) {
        stop(sprintf("Missing required caQTL columns: %s", paste(missing_cols, collapse = ", ")))
    }

    dt[, Convergence_status := suppressWarnings(as.integer(Convergence_status))]
    dt <- dt[Convergence_status == 0]
    if (nrow(dt) == 0) {
        return(dt)
    }

    dt <- unique(dt, by = "rs_ID")
    dt[, SNP_position := as.integer(SNP_position)]
    dt[, af := as.numeric(Allele_frequency)]
    dt[, chisq := pmax(as.numeric(get("Chi-square_statistic")), 0)]
    dt[, pi := as.numeric(Effect_size)]
    # 这里不是真的Z值（signed z），准确是Z值的绝对值，
    dt[, z := sqrt(chisq)]
    dt[, slope_se := NA_real_]
    dt[
        is.finite(af) & af > 0 & af < 1 & is.finite(chisq),
        slope_se := 1 / sqrt(2 * af * (1 - af) * (chisq + sample_size))
    ]
    dt[, slope := sign(pi - 0.5) * z * slope_se]
    dt[!is.finite(slope) | !is.finite(slope_se), `:=`(slope = 0.0, slope_se = 1.0)]
    dt[, pval_nominal := pchisq(chisq, df = 1, lower.tail = FALSE)]

    peak_meta <- parse_peak_feature_id(dt$Feature_ID)
    dt <- cbind(dt, peak_meta)
    dt[, peak_center := as.integer(floor((peak_start + peak_end) / 2))]
    dt[, distance_to_peak_center := as.integer(SNP_position - peak_center)]
    dt[, variant_id := as.character(rs_ID)]
    dt[, chr := as.character(Chromosome)]
    dt[, pos := as.integer(SNP_position)]
    dt[, A1 := as.character(Ref_allele)]
    dt[, A2 := as.character(Alt_allele)]
    # A1 and A2 are the reference and alternative alleles as RASQUAL reports
    # them. They do not say which allele `slope` refers to, so name it: RASQUAL's
    # Effect_size is the allelic fraction of the alternative allele, so
    # sign(pi - 0.5) makes `slope` the effect of the alternative allele.
    dt[, effect_allele := as.character(Alt_allele)]
    dt[]
}
