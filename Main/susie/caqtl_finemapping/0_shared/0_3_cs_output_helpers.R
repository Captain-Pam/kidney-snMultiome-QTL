#!/usr/bin/env Rscript
# Purpose:
# Provide helper functions for exporting SuSiE credible sets in a way that is
# explicit about duplicate sets and produces stable per-variant CS labels.
#
# Input:
# 1. A fitted SuSiE object returned by runsusie()/susie_rss().
# 2. A per-variant table derived from summary(fitted_rss)$vars.
#
# Output:
# 1. A table mapping original CS labels to deduplicated CS labels.
# 2. A long-form credible set membership table for export.
# 3. A per-variant table with deduplicated CS labels.
#
# Example:
# source("0_3_cs_output_helpers.R")
# cs_tables <- build_credible_set_tables(fitted_rss)
# vars <- apply_deduplicated_cs(summary(fitted_rss)$vars, cs_tables$cs_map)

suppressPackageStartupMessages({
    library(data.table)
})

empty_cs_map <- function() {
    data.table(
        original_cs = integer(),
        cs_key = character(),
        canonical_cs = integer(),
        dedup_cs = integer(),
        is_duplicate_cs = logical()
    )
}

empty_cs_members <- function() {
    data.table(
        original_cs = integer(),
        canonical_cs = integer(),
        dedup_cs = integer(),
        is_duplicate_cs = logical(),
        variable = integer(),
        snp = character(),
        variable_prob = numeric(),
        cs_log10bf = numeric(),
        cs_coverage = numeric(),
        requested_coverage = numeric(),
        cs_min_abs_corr = numeric(),
        cs_mean_abs_corr = numeric(),
        cs_median_abs_corr = numeric()
    )
}

make_cs_key <- function(variable_ids) {
    paste(sort(as.integer(unique(variable_ids))), collapse = ",")
}

build_credible_set_tables <- function(fitted_rss) {
    if (is.null(fitted_rss$sets) || is.null(fitted_rss$sets$cs) || length(fitted_rss$sets$cs) == 0) {
        return(list(cs_map = empty_cs_map(), members = empty_cs_members()))
    }

    cs_list <- fitted_rss$sets$cs
    original_cs <- as.integer(fitted_rss$sets$cs_index)
    cs_key <- vapply(cs_list, function(x) make_cs_key(unname(x)), character(1))

    cs_map <- data.table(
        original_cs = original_cs,
        cs_key = cs_key
    )
    cs_map[, canonical_cs := min(original_cs), by = cs_key]
    canonical_levels <- sort(unique(cs_map$canonical_cs))
    cs_map[, dedup_cs := match(canonical_cs, canonical_levels)]
    cs_map[, is_duplicate_cs := original_cs != canonical_cs]
    setorder(cs_map, original_cs)

    purity_dt <- as.data.table(fitted_rss$sets$purity)
    if (nrow(purity_dt) == 0) {
        purity_dt <- data.table(
            min.abs.corr = rep(NA_real_, length(cs_list)),
            mean.abs.corr = rep(NA_real_, length(cs_list)),
            median.abs.corr = rep(NA_real_, length(cs_list))
        )
    }

    cs_summary <- data.table(
        original_cs = original_cs,
        cs_log10bf = fitted_rss$lbf[original_cs] / log(10),
        cs_coverage = fitted_rss$sets$coverage,
        requested_coverage = rep(fitted_rss$sets$requested_coverage, length(cs_list))
    )
    cs_summary <- cbind(cs_summary, purity_dt)
    setnames(
        cs_summary,
        old = c("min.abs.corr", "mean.abs.corr", "median.abs.corr"),
        new = c("cs_min_abs_corr", "cs_mean_abs_corr", "cs_median_abs_corr")
    )
    cs_summary <- merge(cs_summary, cs_map, by = "original_cs", all.x = TRUE, sort = FALSE)

    members <- rbindlist(lapply(seq_along(cs_list), function(i) {
        cs_vector <- cs_list[[i]]
        data.table(
            original_cs = original_cs[i],
            variable = as.integer(unname(cs_vector)),
            snp = names(cs_vector)
        )
    }))
    members <- merge(members, cs_summary, by = "original_cs", all.x = TRUE, sort = FALSE)
    members[, variable_prob := unname(fitted_rss$pip[snp])]
    setcolorder(members, c(
        "original_cs", "canonical_cs", "dedup_cs", "is_duplicate_cs", "variable",
        "snp", "variable_prob", "cs_log10bf", "cs_coverage", "requested_coverage",
        "cs_min_abs_corr", "cs_mean_abs_corr", "cs_median_abs_corr"
    ))
    setorder(members, dedup_cs, original_cs, -variable_prob, variable)

    list(cs_map = cs_map, members = members)
}

apply_deduplicated_cs <- function(summary_vars, cs_map) {
    vars_dt <- as.data.table(summary_vars)
    if (!("cs" %in% names(vars_dt))) {
        stop("summary_vars must contain a cs column.")
    }
    vars_dt[, row_id := seq_len(.N)]
    vars_dt[, cs := as.integer(cs)]
    vars_dt[, cs_original := as.integer(cs)]
    if (nrow(cs_map) == 0) {
        vars_dt[, row_id := NULL]
        return(as.data.frame(vars_dt))
    }

    vars_dt <- merge(
        vars_dt,
        cs_map[, .(original_cs, dedup_cs)],
        by.x = "cs_original",
        by.y = "original_cs",
        all.x = TRUE,
        sort = FALSE
    )
    vars_dt[cs_original > 0 & !is.na(dedup_cs), cs := as.integer(dedup_cs)]
    setorder(vars_dt, row_id)
    vars_dt[, c("dedup_cs", "row_id") := NULL]
    as.data.frame(vars_dt)
}
