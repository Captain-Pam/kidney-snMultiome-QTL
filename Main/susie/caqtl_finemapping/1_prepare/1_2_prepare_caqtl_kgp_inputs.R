#!/usr/bin/env Rscript
# Purpose:
# Prepare per-peak PLINK and SuSiE input files for the caQTL 1KGP hg38 LD
# workflow, and create chunk manifests for Slurm execution.
#
# Input:
# 1. RESULT_ROOT/2_data/full_cases.tsv from 1_1_make_caqtl_kgp_manifest.R.
# 2. caQTL RASQUAL FDR0.1 tables, caQTL sample summary, and peak counts files.
# 3. 1KGP EUR hg38 PLINK BIM/FAM files.
#
# Output:
# 1. Per-case variant_match_metadata.tsv, caqtl_susie_input.tsv,
#    variants.extract.txt, a1_alleles.tsv, and samples.keep files.
# 2. RESULT_ROOT/2_data/prepared_cases.tsv and prepared_case_ids.txt.
# 3. RESULT_ROOT/2_data/peak_chunks/chunk_manifest.tsv.
#
# Example:
# Rscript 1_2_prepare_caqtl_kgp_inputs.R \
#   --result-root /path/to/data/caqtl_susie_1kgp_hg38 \
#   --chunk-size 100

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
default_summary_file <- "data/caqtl/caqtl_summary.csv"
default_counts_template <- "data/caqtl/%s_peaks/counts.mtx.peak501.txt"
default_kgp_prefix <- Sys.getenv("KGP_PLINK_PREFIX", unset = "data/reference/1kgp/hg38_eur")

parser <- arg_parser("Prepare caQTL 1KGP SuSiE inputs.")
parser <- add_argument(parser, "--result-root", default = default_result_root,
                       help = "Result root for the caQTL 1KGP SuSiE workflow.")
parser <- add_argument(parser, "--caqtl-summary", default = default_summary_file,
                       help = "caqtl_summary.csv with cell_type and samples columns.")
parser <- add_argument(parser, "--counts-template", default = default_counts_template,
                       help = "Template for counts.mtx.peak501.txt files.")
parser <- add_argument(parser, "--kgp-plink-prefix", default = default_kgp_prefix,
                       help = "1KGP hg38 EUR PLINK prefix.")
parser <- add_argument(parser, "--palindromic-policy", default = "keep",
                       help = "Palindromic SNP policy: keep or drop.")
parser <- add_argument(parser, "--min-snps", type = "integer", default = 1,
                       help = "Minimum allele-matched SNP count required for a prepared case.")
parser <- add_argument(parser, "--chunk-size", type = "integer", default = 100,
                       help = "Number of prepared cases per Slurm array chunk.")
args <- parse_args(parser)

if (!args$palindromic_policy %in% c("keep", "drop")) {
    stop("--palindromic-policy must be keep or drop.")
}
if (args$min_snps < 1L) {
    stop("--min-snps must be >= 1.")
}
if (args$chunk_size < 1L) {
    stop("--chunk-size must be >= 1.")
}

cases_file <- file.path(args$result_root, "2_data", "full_cases.tsv")
if (!file.exists(cases_file)) {
    stop(sprintf("Case manifest not found: %s", cases_file))
}

bim <- caqtl_kgp_read_bim(paste0(args$kgp_plink_prefix, ".bim"))
fam <- caqtl_kgp_read_fam(paste0(args$kgp_plink_prefix, ".fam"))
cases <- fread(cases_file)
case_root <- file.path(args$result_root, "2_data", "cases")
chunk_root <- file.path(args$result_root, "2_data", "peak_chunks")
dir.create(case_root, recursive = TRUE, showWarnings = FALSE)
dir.create(chunk_root, recursive = TRUE, showWarnings = FALSE)

prepare_one_case <- function(case_row, caqtl_celltype, bim_celltype, sample_size, sd_map) {
    case_id <- as.character(case_row$case_id)
    celltype <- as.character(case_row$celltype)
    peak_id <- as.character(case_row$peak_id)
    case_dir <- file.path(case_root, celltype, case_id)
    dir.create(case_dir, recursive = TRUE, showWarnings = FALSE)

    dt_peak <- caqtl_celltype[Feature_ID == peak_id]
    peak <- prepare_caqtl_peak_table(dt_peak, sample_size)
    raw_snps <- nrow(peak)
    if (raw_snps > 0L) {
        peak <- caqtl_kgp_add_reference_variant_id(peak)
    }

    if (nrow(peak) == 0L) {
        return(data.table(
            case_id = case_id,
            case_index = case_row$case_index,
            celltype = celltype,
            peak_id = peak_id,
            case_dir = case_dir,
            raw_snps = 0L,
            matched_bim_snps = 0L,
            kept_snps = 0L,
            sample_count = nrow(fam),
            N = as.integer(sample_size),
            sdY = unname(sd_map[peak_id]),
            palindromic_snps = 0L,
            ambiguous_allele_snps = 0L,
            allele_mismatch_snps = 0L,
            missing_in_bim_snps = 0L,
            duplicated_kgp_snps = 0L,
            status = "no_converged_snps"
        ))
    }

    bim_case <- bim_celltype[kgp_variant_id %in% peak$kgp_variant_id]
    matched <- caqtl_kgp_match_to_bim(peak, bim_case, palindromic_policy = args$palindromic_policy)
    if (!"pos" %in% names(matched)) {
        if ("SNP_position" %in% names(matched)) {
            matched[, pos := as.integer(SNP_position)]
        } else if ("pos.x" %in% names(matched)) {
            matched[, pos := as.integer(pos.x)]
        } else {
            stop(sprintf("Prepared caQTL input lacks SNP position for case_id=%s.", case_id))
        }
    }
    kept <- matched[keep_variant == TRUE]
    dup_kgp <- unique(kept$kgp_variant_id[duplicated(kept$kgp_variant_id)])
    if (length(dup_kgp) > 0L) {
        kept <- kept[!kgp_variant_id %in% dup_kgp]
        matched[kgp_variant_id %in% dup_kgp, `:=`(
            keep_variant = FALSE,
            drop_reason = "duplicated_kgp_variant_id"
        )]
    }
    matched_bim_snps <- matched[!is.na(bim_a0) & !is.na(bim_a1), .N]

    fwrite(matched, file.path(case_dir, "variant_match_metadata.tsv"), sep = "\t")
    fwrite(fam[, .(fid, iid)], file.path(case_dir, "samples.keep"), sep = "\t", col.names = FALSE)

    status <- "prepared"
    if (nrow(kept) < args$min_snps) {
        status <- "too_few_matched_snps"
    }
    if (status == "prepared") {
        fwrite(data.table(kgp_variant_id = kept$kgp_variant_id), file.path(case_dir, "variants.extract.txt"), col.names = FALSE)
        fwrite(kept[, .(kgp_variant_id, plink_a1)], file.path(case_dir, "a1_alleles.tsv"), sep = "\t", col.names = FALSE)
        fwrite(kept, file.path(case_dir, "caqtl_susie_input.tsv"), sep = "\t")
    }

    data.table(
        case_id = case_id,
        case_index = case_row$case_index,
        celltype = celltype,
        peak_id = peak_id,
        case_dir = case_dir,
        raw_snps = as.integer(raw_snps),
        matched_bim_snps = as.integer(matched_bim_snps),
        kept_snps = as.integer(nrow(kept)),
        sample_count = nrow(fam),
        N = as.integer(sample_size),
        sdY = unname(sd_map[peak_id]),
        palindromic_snps = matched[is_palindromic == TRUE, .N],
        ambiguous_allele_snps = matched[drop_reason %chin% "ambiguous_allele_match", .N],
        allele_mismatch_snps = matched[drop_reason %chin% "allele_mismatch", .N],
        missing_in_bim_snps = matched[drop_reason %chin% "missing_in_bim", .N],
        duplicated_kgp_snps = as.integer(length(dup_kgp)),
        status = status
    )
}

prepared_list <- list()
for (ct in sort(unique(cases$celltype))) {
    message(sprintf("[prepare celltype] %s", ct))
    ct_cases <- cases[celltype == ct]
    caqtl_file <- unique(ct_cases$caqtl_file)
    if (length(caqtl_file) != 1L || !file.exists(caqtl_file)) {
        stop(sprintf("Invalid caQTL file for %s: %s", ct, paste(caqtl_file, collapse = ",")))
    }
    caqtl <- read_caqtl_results(caqtl_file)
    caqtl[, Feature_ID := as.character(Feature_ID)]
    caqtl <- caqtl[Feature_ID %in% ct_cases$peak_id]
    caqtl[, kgp_variant_id := paste(as.character(Chromosome), as.integer(SNP_position), sep = ":")]
    bim_ct <- bim[kgp_variant_id %in% unique(caqtl$kgp_variant_id)]
    sample_size <- get_caqtl_sample_size(args$caqtl_summary, ct)
    counts_file <- sprintf(args$counts_template, ct)
    sd_map <- read_peak_sd_map(counts_file, ct_cases$peak_id)

    prepared_list[[ct]] <- rbindlist(lapply(seq_len(nrow(ct_cases)), function(i) {
        prepare_one_case(ct_cases[i], caqtl, bim_ct, sample_size, sd_map)
    }), fill = TRUE)
}

prepared <- rbindlist(prepared_list, fill = TRUE)
merge_cols <- c("case_id", "association_rows", "min_q_val")
prepared <- merge(prepared, cases[, ..merge_cols], by = "case_id", all.x = TRUE, sort = FALSE)
setorder(prepared, case_index)

data_dir <- file.path(args$result_root, "2_data")
prepared_tsv <- file.path(data_dir, "prepared_cases.tsv")
prepared_ids <- file.path(data_dir, "prepared_case_ids.txt")
fwrite(prepared, prepared_tsv, sep = "\t")
fwrite(prepared[status == "prepared", .(case_id)], prepared_ids, sep = "\t", col.names = FALSE)

prepared_id_dt <- prepared[status == "prepared", .(case_id)]
chunk_rows <- list()
if (nrow(prepared_id_dt) > 0L) {
    n_chunks <- ceiling(nrow(prepared_id_dt) / args$chunk_size)
    for (chunk_idx in seq_len(n_chunks)) {
        start_idx <- ((chunk_idx - 1L) * args$chunk_size) + 1L
        end_idx <- min(nrow(prepared_id_dt), chunk_idx * args$chunk_size)
        chunk_label <- sprintf("chunk_%04d", chunk_idx)
        case_file <- file.path(chunk_root, sprintf("%s.txt", chunk_label))
        fwrite(prepared_id_dt[start_idx:end_idx], case_file, sep = "\t", col.names = FALSE)
        chunk_rows[[chunk_idx]] <- data.table(
            chunk_index = chunk_idx,
            chunk_label = chunk_label,
            case_file = case_file,
            n_cases = end_idx - start_idx + 1L,
            start_index = start_idx,
            end_index = end_idx
        )
    }
}
chunk_manifest <- rbindlist(chunk_rows, fill = TRUE)
chunk_manifest_file <- file.path(chunk_root, "chunk_manifest.tsv")
fwrite(chunk_manifest, chunk_manifest_file, sep = "\t")

doc_dir <- file.path(args$result_root, "9_doc")
dir.create(doc_dir, recursive = TRUE, showWarnings = FALSE)
run_doc <- file.path(doc_dir, "2_caqtl_kgp_prepare_run.md")
writeLines(c(
    "# caQTL 1KGP Prepare Run",
    "",
    sprintf("- Date: %s", format(Sys.time(), "%F %T")),
    sprintf("- Code: %s", normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)[1]), mustWork = FALSE)),
    sprintf("- Result root: %s", args$result_root),
    sprintf("- 1KGP PLINK prefix: %s", args$kgp_plink_prefix),
    sprintf("- palindromic_policy: %s", args$palindromic_policy),
    sprintf("- min_snps: %d", args$min_snps),
    sprintf("- chunk_size: %d", args$chunk_size),
    sprintf("- Prepared cases: %d / %d", prepared[status == "prepared", .N], nrow(prepared)),
    sprintf("- Chunk count: %d", nrow(chunk_manifest)),
    sprintf("- Prepared TSV: %s", prepared_tsv),
    sprintf("- Chunk manifest: %s", chunk_manifest_file)
), run_doc)

message(sprintf("[prepared cases] %d/%d", prepared[status == "prepared", .N], nrow(prepared)))
message(sprintf("[chunks] %d", nrow(chunk_manifest)))
message(sprintf("[out] %s", prepared_tsv))
