#!/usr/bin/env Rscript
# Purpose:
# Run SuSiE RSS for one caQTL 1KGP hg38 LD peak-celltype case after PLINK raw
# genotype export. PLINK dosage is forced to the caQTL A1 representation, so
# this script uses the prepared caQTL slope without additional beta flipping.
#
# Input:
# 1. RESULT_ROOT/2_data/prepared_cases.tsv and one case_id.
# 2. Per-case caqtl_susie_input.tsv, case_subset.bim, and case_genotypes.raw.
#
# Output:
# 1. Per-case rss.rds, res_susie.csv, credible_sets.csv, and optional susie.pdf.
# 2. Per-case summary TSV under RESULT_ROOT/4_summary/case_summaries.
#
# Example:
# Rscript 2_1_run_one_caqtl_kgp_peak.R \
#   --result-root /path/to/data/caqtl_susie_1kgp_hg38 \
#   --case-id CNT_CD_PC__chr1-933033-933534

suppressPackageStartupMessages({
    library(argparser)
    library(coloc)
    library(data.table)
    library(ggplot2)
    library(gridExtra)
    library(susieR)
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
source(file.path(module_root, "0_shared", "0_3_cs_output_helpers.R"))

default_result_root <- Sys.getenv("CAQTL_SUSIE_DIR", unset = "data/caqtl_susie_1kgp_hg38")

parser <- arg_parser("Run SuSiE for one caQTL 1KGP hg38 LD case.")
parser <- add_argument(parser, "--result-root", default = default_result_root,
                       help = "caQTL 1KGP SuSiE result root.")
parser <- add_argument(parser, "--case-id", help = "Case ID to run.")
parser <- add_argument(parser, "--prepared-cases", default = NA,
                       help = "Prepared case TSV. Default: RESULT_ROOT/2_data/prepared_cases.tsv.")
parser <- add_argument(parser, "--outlier-thres", type = "numeric", default = 5,
                       help = "Outlier threshold for kriging_rss.")
parser <- add_argument(parser, "--min-susie-snps", type = "integer", default = 1,
                       help = "Minimum post-outlier SNP count for SuSiE.")
parser <- add_argument(parser, "--keep-ld-rds", default = "false",
                       help = "Save per-case mean-imputed LD RDS: true or false.")
parser <- add_argument(parser, "--plot-policy", default = "cs_only",
                       help = "Plot policy: cs_only, all, or none.")
args <- parse_args(parser)

if (is.null(args$case_id) || !nzchar(args$case_id)) {
    stop("--case-id is required.")
}
if (is.na(args$prepared_cases)) {
    args$prepared_cases <- file.path(args$result_root, "2_data", "prepared_cases.tsv")
}
if (!args$keep_ld_rds %in% c("true", "false")) {
    stop("--keep-ld-rds must be true or false.")
}
if (!args$plot_policy %in% c("cs_only", "all", "none")) {
    stop("--plot-policy must be cs_only, all, or none.")
}

summary_dir <- file.path(args$result_root, "4_summary", "case_summaries")
output_root <- file.path(args$result_root, "3_outputs")
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)

prepared <- fread(args$prepared_cases)
case_row <- prepared[case_id == args$case_id]
if (nrow(case_row) != 1L) {
    stop(sprintf("Expected exactly one prepared row for case_id=%s, found %s", args$case_id, nrow(case_row)))
}

summary_file <- file.path(summary_dir, sprintf("%s.tsv", args$case_id))

# coloc::runsusie() is called with repeat_until_convergence = FALSE, so a fit
# that does not converge within max_iter is raised as an error, like the other
# causes below. Record which cause it was as its own field, rather than leaving
# it to be read out of the free-text message.
classify_susie_failure <- function(msg) {
    if (!is.character(msg) || length(msg) != 1L || is.na(msg)) {
        return("other")
    }
    if (grepl("did not converge", msg, fixed = TRUE)) {
        return("not_converged")
    }
    if (grepl("Estimated prior variance is unreasonably large", msg, fixed = TRUE)) {
        return("prior_variance_too_large")
    }
    if (grepl("argument is of length zero", msg, fixed = TRUE)) {
        return("single_snp")
    }
    "other"
}

write_summary <- function(status, message_text = NA_character_, extra = list()) {
    base <- data.table(
        case_id = case_row$case_id,
        case_index = case_row$case_index,
        celltype = case_row$celltype,
        peak_id = case_row$peak_id,
        kgp_status = status,
        message = message_text,
        # Set only for kgp_status == "susie_failed"; NA everywhere else. Declared
        # here so every per-case file carries the column.
        fail_reason = NA_character_,
        raw_snps = case_row$raw_snps,
        matched_bim_snps = case_row$matched_bim_snps,
        kept_snps = case_row$kept_snps,
        palindromic_snps = case_row$palindromic_snps,
        ambiguous_allele_snps = case_row$ambiguous_allele_snps,
        allele_mismatch_snps = case_row$allele_mismatch_snps,
        missing_in_bim_snps = case_row$missing_in_bim_snps,
        duplicated_kgp_snps = case_row$duplicated_kgp_snps,
        susie_input_snps = NA_integer_,
        zero_variance_snps = NA_integer_,
        outlier_snps = NA_integer_,
        finemap_snps = NA_integer_,
        N = as.integer(case_row$N),
        sdY = as.numeric(case_row$sdY),
        lambda = NA_real_,
        alignment = NA_real_,
        converge = 0L,
        kgp_cs = 0L,
        kgp_max_pip = NA_real_,
        kgp_top_snp = NA_character_,
        kgp_top_pip = NA_real_,
        pdf_written = FALSE,
        output_dir = NA_character_
    )
    if (length(extra) > 0L) {
        for (nm in names(extra)) {
            base[, (nm) := extra[[nm]]]
        }
    }
    fwrite(base, summary_file, sep = "\t")
    base
}

tryCatch({
    if (case_row$status != "prepared") {
        write_summary(case_row$status, "Case was not prepared for SuSiE.")
        quit(status = 0)
    }

    case_dir <- case_row$case_dir
    caqtl_path <- file.path(case_dir, "caqtl_susie_input.tsv")
    subset_bim <- file.path(case_dir, "case_subset.bim")
    raw_path <- file.path(case_dir, "case_genotypes.raw")
    required <- c(caqtl_path, subset_bim, raw_path)
    missing <- required[!file.exists(required)]
    if (length(missing) > 0L) {
        write_summary("missing_plink_raw", paste(missing, collapse = ";"))
        quit(status = 0)
    }

    caqtl <- fread(caqtl_path)
    if (!"pos" %in% names(caqtl)) {
        if ("SNP_position" %in% names(caqtl)) {
            caqtl[, pos := as.integer(SNP_position)]
        } else if ("pos.x" %in% names(caqtl)) {
            caqtl[, pos := as.integer(pos.x)]
        } else {
            write_summary("missing_position", "caQTL input lacks SNP position column.")
            quit(status = 0)
        }
    }
    ld_m <- tryCatch(caqtl_kgp_compute_ld_from_plink_raw(raw_path, subset_bim), error = function(e) e)
    if (inherits(ld_m, "error")) {
        write_summary("ld_read_failed", conditionMessage(ld_m))
        quit(status = 0)
    }
    dropped_zero_variance <- attr(ld_m, "dropped_zero_variance")
    if (args$keep_ld_rds == "true") {
        saveRDS(ld_m, file.path(case_dir, "case_ld_mean_imputed.rds"))
    }

    keep_ids <- rownames(ld_m)[rownames(ld_m) %in% caqtl$kgp_variant_id]
    if (length(keep_ids) == 0L) {
        write_summary("no_ld_caqtl_overlap", "No LD variants match caQTL input.")
        quit(status = 0)
    }
    caqtl <- caqtl[match(keep_ids, kgp_variant_id)]
    ld_m <- ld_m[keep_ids, keep_ids, drop = FALSE]
    caqtl <- caqtl[is.finite(slope) & is.finite(slope_se) & slope_se > 0]
    keep_ids <- caqtl$kgp_variant_id
    ld_m <- ld_m[keep_ids, keep_ids, drop = FALSE]
    input_n <- nrow(caqtl)
    if (input_n < args$min_susie_snps) {
        write_summary("too_few_snps", "Too few finite beta/SE SNPs after LD matching.", list(
            susie_input_snps = input_n,
            zero_variance_snps = length(dropped_zero_variance),
            finemap_snps = input_n
        ))
        quit(status = 0)
    }

    N <- as.integer(case_row$N)
    z <- caqtl$slope / caqtl$slope_se
    condz_in <- tryCatch(kriging_rss(z, data.matrix(ld_m), n = N), error = function(e) e)
    if (inherits(condz_in, "error")) {
        write_summary("kriging_failed", conditionMessage(condz_in), list(
            susie_input_snps = input_n,
            zero_variance_snps = length(dropped_zero_variance),
            finemap_snps = input_n
        ))
        quit(status = 0)
    }
    outlier <- which(abs(condz_in$conditional_dist$z_std_diff) > args$outlier_thres)
    if (length(outlier) > 0L) {
        caqtl <- caqtl[-outlier]
        ld_m <- ld_m[-outlier, -outlier, drop = FALSE]
    }
    if (nrow(caqtl) < args$min_susie_snps) {
        write_summary("too_few_snps", "Too few SNPs after kriging outlier removal.", list(
            susie_input_snps = input_n,
            zero_variance_snps = length(dropped_zero_variance),
            outlier_snps = length(outlier),
            finemap_snps = nrow(caqtl)
        ))
        quit(status = 0)
    }
    # coloc::runsusie() checks LD dimnames against d1$snp. The LD matrix was
    # built by 1KGP chr:pos IDs, while output-facing caQTL SNP IDs keep rs_ID
    # style chr:pos:Ref:Alt labels, so rename only after all LD subsetting.
    rownames(ld_m) <- caqtl$variant_id
    colnames(ld_m) <- caqtl$variant_id

    d1 <- list(
        beta = caqtl$slope,
        varbeta = caqtl$slope_se^2,
        snp = caqtl$variant_id,
        position = caqtl$pos,
        type = "quant",
        # No frequency filter is applied here. RASQUAL has already restricted
        # the input to 0.05 <= AF <= 0.95, so every SNP reaching this point is
        # at MAF >= 0.05.
        MAF = pmin(caqtl$af, 1 - caqtl$af),
        LD = data.matrix(ld_m),
        N = N
    )
    lambda <- tryCatch(estimate_s_rss(d1$beta / sqrt(d1$varbeta), d1$LD, N), error = function(e) NA_real_)
    alignment <- tryCatch(check_alignment(d1, do_plot = FALSE), error = function(e) NA_real_)
    fitted_rss <- tryCatch({
        runsusie(d1, max_iter = 500, repeat_until_convergence = FALSE)
    }, error = function(e) e)
    if (inherits(fitted_rss, "error")) {
        write_summary("susie_failed", conditionMessage(fitted_rss), list(
            fail_reason = classify_susie_failure(conditionMessage(fitted_rss)),
            susie_input_snps = input_n,
            zero_variance_snps = length(dropped_zero_variance),
            outlier_snps = length(outlier),
            finemap_snps = nrow(caqtl),
            lambda = as.numeric(lambda),
            alignment = as.numeric(alignment)
        ))
        quit(status = 0)
    }

    outdir <- file.path(output_root, case_row$celltype, case_row$peak_id)
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(fitted_rss, file.path(outdir, "rss.rds"))

    caqtl[, variable := seq_len(.N)]
    cs_tables <- build_credible_set_tables(fitted_rss)
    summary_vars <- apply_deduplicated_cs(summary(fitted_rss)$vars, cs_tables$cs_map)
    res_susie <- merge(caqtl, summary_vars, by = "variable", all.x = TRUE)
    if (!"cs" %in% names(res_susie)) {
        res_susie[, cs := -1L]
    }
    res_susie[, `:=`(
        peak_id = case_row$peak_id,
        celltype = case_row$celltype,
        N = N,
        sdY = as.numeric(case_row$sdY),
        position = pos
    )]
    res_susie_cols <- c(
        "peak_id", "celltype", "N", "sdY", "variable", "variant_id",
        "kgp_variant_id", "position", "distance_to_peak_center", "af",
        "A1", "A2", "effect_allele", "pval_nominal", "slope", "slope_se", "match_type",
        "id_harmonized", "flip_beta_for_audit", "is_palindromic", "plink_a1",
        "variable_prob", "cs"
    )
    res_susie_cols <- intersect(res_susie_cols, names(res_susie))
    res_susie_out <- res_susie[, ..res_susie_cols]

    credible_sets <- merge(
        cs_tables$members,
        caqtl[, .(
            variable, variant_id, kgp_variant_id, Feature_ID, pos,
            pval_nominal, slope, slope_se, match_type, id_harmonized,
            flip_beta_for_audit, is_palindromic, plink_a1
        )],
        by = "variable",
        all.x = TRUE,
        sort = FALSE
    )
    if (nrow(credible_sets) > 0L) {
        credible_sets[, `:=`(
            peak_id = case_row$peak_id,
            celltype = case_row$celltype,
            N = N,
            sdY = as.numeric(case_row$sdY)
        )]
    }

    fwrite(res_susie_out, file.path(outdir, "res_susie.csv"))
    fwrite(credible_sets, file.path(outdir, "credible_sets.csv"))

    tmp_cs <- res_susie_out$cs
    n_cs <- length(unique(tmp_cs[tmp_cs != -1]))
    max_idx <- which.max(res_susie_out$variable_prob)
    max_pip <- if (length(max_idx) > 0L) res_susie_out$variable_prob[max_idx] else NA_real_
    top_snp <- if (length(max_idx) > 0L) res_susie_out$variant_id[max_idx] else NA_character_

    pdf_written <- FALSE
    if (args$plot_policy == "all" || (args$plot_policy == "cs_only" && n_cs > 0L)) {
        res_plot <- copy(as.data.table(res_susie_out))
        res_plot[, cs := as.factor(cs)]
        x_limits <- range(res_plot$distance_to_peak_center, na.rm = TRUE)
        x_scale <- scale_x_continuous(
            limits = x_limits,
            expand = expansion(mult = c(0.02, 0.02))
        )
        p1 <- ggplot(res_plot, aes(x = distance_to_peak_center, y = -log10(pval_nominal))) +
            geom_point(color = "grey70", size = 1.2) +
            geom_point(data = res_plot[cs != -1], aes(color = cs), size = 1.7) +
            x_scale +
            xlab("Distance to peak center (bp)") +
            ylab("-log10(P)") +
            ggtitle(sprintf("%s | %s | CS=%d", case_row$celltype, case_row$peak_id, n_cs)) +
            theme_classic()
        p2 <- ggplot(res_plot, aes(x = distance_to_peak_center, y = variable_prob)) +
            geom_point(color = "grey70", size = 1.2) +
            geom_point(data = res_plot[cs != -1], aes(color = cs), size = 1.7) +
            x_scale +
            xlab("Distance to peak center (bp)") +
            ylab("PIP") +
            coord_cartesian(ylim = c(0, 1)) +
            theme_classic()
        g1 <- ggplotGrob(p1)
        g2 <- ggplotGrob(p2)
        aligned_widths <- grid::unit.pmax(g1$widths, g2$widths)
        g1$widths <- aligned_widths
        g2$widths <- aligned_widths
        g_combined <- arrangeGrob(g1, g2, nrow = 2)
        ggsave(
            filename = file.path(outdir, "susie.pdf"),
            plot = g_combined,
            width = 10,
            height = 4,
            units = "in"
        )
        pdf_written <- TRUE
    }

    write_summary(ifelse(n_cs > 0L, "ran", "ran_no_cs"),
                  ifelse(n_cs > 0L, NA_character_, "SuSiE ran but no credible set passed purity filters."),
                  list(
                      susie_input_snps = input_n,
                      zero_variance_snps = length(dropped_zero_variance),
                      outlier_snps = length(outlier),
                      finemap_snps = nrow(caqtl),
                      lambda = as.numeric(lambda),
                      alignment = as.numeric(alignment),
                      converge = 1L,
                      kgp_cs = as.integer(n_cs),
                      kgp_max_pip = as.numeric(max_pip),
                      kgp_top_snp = top_snp,
                      kgp_top_pip = as.numeric(max_pip),
                      pdf_written = pdf_written,
                      output_dir = outdir
                  ))
}, error = function(e) {
    write_summary("runner_failed", conditionMessage(e))
    quit(status = 0)
})
