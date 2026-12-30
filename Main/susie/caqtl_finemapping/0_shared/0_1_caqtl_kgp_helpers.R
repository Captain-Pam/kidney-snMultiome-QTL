#!/usr/bin/env Rscript
# Purpose:
# Shared helper functions for the caQTL 1KGP hg38 LD SuSiE workflow.
#
# Input:
# 1. caQTL summary rows with variant_id, chr, pos, A1, and A2 columns.
# 2. PLINK BIM/FAM files from the 1KGP hg38 EUR reference.
# 3. PLINK --recode A raw genotype output.
#
# Output:
# 1. caQTL-to-1KGP allele harmonization metadata.
# 2. Mean-imputed genotype correlation matrices for SuSiE RSS.
#
# Example:
# source("0_1_caqtl_kgp_helpers.R")

suppressPackageStartupMessages({
    library(data.table)
})

caqtl_kgp_normalize_allele <- function(x) {
    x <- toupper(trimws(as.character(x)))
    x[is.na(x)] <- NA_character_
    x[x == ""] <- NA_character_
    x
}

caqtl_kgp_is_dna_allele <- function(x) {
    !is.na(x) & grepl("^[ACGT]+$", x)
}

caqtl_kgp_is_simple_snp <- function(a1, a2) {
    caqtl_kgp_is_dna_allele(a1) & caqtl_kgp_is_dna_allele(a2) &
        nchar(a1) == 1L & nchar(a2) == 1L
}

caqtl_kgp_is_palindromic_snp <- function(a1, a2) {
    caqtl_kgp_is_simple_snp(a1, a2) & paste0(a1, a2) %in% c("AT", "TA", "CG", "GC")
}

caqtl_kgp_complement_allele <- function(x) {
    x <- caqtl_kgp_normalize_allele(x)
    out <- rep(NA_character_, length(x))
    valid <- caqtl_kgp_is_dna_allele(x)
    if (any(valid)) {
        chars <- strsplit(x[valid], "", fixed = TRUE)
        comp <- vapply(chars, function(tokens) {
            mapped <- c(A = "T", T = "A", C = "G", G = "C")[tokens]
            if (any(is.na(mapped))) {
                return(NA_character_)
            }
            paste0(mapped, collapse = "")
        }, character(1))
        out[valid] <- comp
    }
    out
}

caqtl_kgp_safe_case_id <- function(celltype, peak_id) {
    raw <- paste(celltype, peak_id, sep = "__")
    gsub("[^A-Za-z0-9_.-]+", "_", raw)
}

caqtl_kgp_add_reference_variant_id <- function(dt) {
    x <- as.data.table(copy(dt))
    required <- c("chr", "pos")
    missing_cols <- setdiff(required, names(x))
    if (length(missing_cols) > 0L) {
        stop(sprintf("Missing required columns for reference ID: %s", paste(missing_cols, collapse = ", ")))
    }
    x[, chr := as.character(chr)]
    x[, pos := as.integer(pos)]
    x[, kgp_variant_id := paste(chr, pos, sep = ":")]
    x[]
}

caqtl_kgp_read_bim <- function(bim_path) {
    if (!file.exists(bim_path)) {
        stop(sprintf("PLINK BIM file not found: %s", bim_path))
    }
    bim <- fread(
        bim_path,
        header = FALSE,
        col.names = c("chr", "kgp_variant_id", "cm", "pos", "bim_a0", "bim_a1")
    )
    bim[, kgp_variant_id := as.character(kgp_variant_id)]
    bim[, bim_a0 := caqtl_kgp_normalize_allele(bim_a0)]
    bim[, bim_a1 := caqtl_kgp_normalize_allele(bim_a1)]
    bim[]
}

caqtl_kgp_read_fam <- function(fam_path) {
    if (!file.exists(fam_path)) {
        stop(sprintf("PLINK FAM file not found: %s", fam_path))
    }
    fam <- fread(
        fam_path,
        header = FALSE,
        col.names = c("fid", "iid", "father", "mother", "sex", "phenotype")
    )
    fam[, `:=`(fid = as.character(fid), iid = as.character(iid))]
    fam[]
}

caqtl_kgp_match_to_bim <- function(caqtl_dt, bim_dt, palindromic_policy = "keep") {
    stopifnot(palindromic_policy %in% c("keep", "drop"))
    caqtl <- as.data.table(copy(caqtl_dt))
    bim <- as.data.table(copy(bim_dt))
    required_caqtl <- c("variant_id", "kgp_variant_id", "A1", "A2")
    missing_caqtl <- setdiff(required_caqtl, names(caqtl))
    if (length(missing_caqtl) > 0L) {
        stop(sprintf("Missing caQTL columns: %s", paste(missing_caqtl, collapse = ", ")))
    }
    required_bim <- c("kgp_variant_id", "bim_a0", "bim_a1")
    missing_bim <- setdiff(required_bim, names(bim))
    if (length(missing_bim) > 0L) {
        stop(sprintf("Missing BIM columns: %s", paste(missing_bim, collapse = ", ")))
    }

    caqtl[, input_order := seq_len(.N)]
    caqtl[, variant_id := as.character(variant_id)]
    caqtl[, kgp_variant_id := as.character(kgp_variant_id)]
    caqtl[, A1 := caqtl_kgp_normalize_allele(A1)]
    caqtl[, A2 := caqtl_kgp_normalize_allele(A2)]
    caqtl[, comp_A1 := caqtl_kgp_complement_allele(A1)]
    caqtl[, comp_A2 := caqtl_kgp_complement_allele(A2)]
    bim[, kgp_variant_id := as.character(kgp_variant_id)]
    bim[, bim_a0 := caqtl_kgp_normalize_allele(bim_a0)]
    bim[, bim_a1 := caqtl_kgp_normalize_allele(bim_a1)]

    merged <- merge(caqtl, bim, by = "kgp_variant_id", all.x = TRUE, sort = FALSE)
    setorder(merged, input_order)

    valid_caqtl <- caqtl_kgp_is_dna_allele(merged$A1) & caqtl_kgp_is_dna_allele(merged$A2)
    valid_bim <- caqtl_kgp_is_dna_allele(merged$bim_a0) & caqtl_kgp_is_dna_allele(merged$bim_a1)
    simple_snp <- caqtl_kgp_is_simple_snp(merged$A1, merged$A2)
    palindromic <- caqtl_kgp_is_palindromic_snp(merged$A1, merged$A2)

    direct <- valid_caqtl & valid_bim &
        merged$A1 == merged$bim_a0 & merged$A2 == merged$bim_a1
    swap <- valid_caqtl & valid_bim &
        merged$A1 == merged$bim_a1 & merged$A2 == merged$bim_a0
    complement <- valid_caqtl & valid_bim & simple_snp & !palindromic &
        merged$comp_A1 == merged$bim_a0 & merged$comp_A2 == merged$bim_a1
    complement_swap <- valid_caqtl & valid_bim & simple_snp & !palindromic &
        merged$comp_A1 == merged$bim_a1 & merged$comp_A2 == merged$bim_a0

    merged[, variant_class := fifelse(
        !valid_caqtl, "invalid",
        fifelse(simple_snp & palindromic, "palindromic",
            fifelse(simple_snp, "snp", "indel")
        )
    )]
    merged[, `:=`(
        hit_direct = direct,
        hit_swap = swap,
        hit_complement = complement,
        hit_complement_swap = complement_swap
    )]
    merged[, n_allele_matches :=
        as.integer(hit_direct) +
        as.integer(hit_swap) +
        as.integer(hit_complement) +
        as.integer(hit_complement_swap)]

    merged[, match_type := NA_character_]
    merged[n_allele_matches == 1L & hit_direct == TRUE, match_type := "direct"]
    merged[n_allele_matches == 1L & hit_swap == TRUE, match_type := "swap"]
    merged[n_allele_matches == 1L & hit_complement == TRUE, match_type := "complement"]
    merged[n_allele_matches == 1L & hit_complement_swap == TRUE, match_type := "complement_swap"]

    merged[, keep_variant := !is.na(match_type)]
    merged[, drop_reason := NA_character_]
    merged[is.na(bim_a0) | is.na(bim_a1), `:=`(keep_variant = FALSE, drop_reason = "missing_in_bim")]
    merged[!valid_caqtl, `:=`(keep_variant = FALSE, drop_reason = "invalid_caqtl_alleles")]
    merged[valid_caqtl & !valid_bim, `:=`(keep_variant = FALSE, drop_reason = "invalid_bim_alleles")]
    merged[valid_caqtl & valid_bim & n_allele_matches == 0L,
        `:=`(keep_variant = FALSE, drop_reason = "allele_mismatch")]
    merged[valid_caqtl & valid_bim & n_allele_matches > 1L,
        `:=`(keep_variant = FALSE, drop_reason = "ambiguous_allele_match")]
    if (palindromic_policy == "drop") {
        merged[variant_class == "palindromic", `:=`(
            keep_variant = FALSE,
            drop_reason = "palindromic_filtered"
        )]
    }

    # For complement matches, PLINK A1 must use the reference-panel allele label
    # that represents the caQTL A1 allele on the opposite strand.
    merged[, plink_a1 := NA_character_]
    merged[keep_variant == TRUE & match_type %chin% c("direct", "swap"), plink_a1 := A1]
    merged[keep_variant == TRUE & match_type %chin% c("complement", "complement_swap"), plink_a1 := comp_A1]
    merged[, is_palindromic := variant_class == "palindromic"]
    merged[, id_harmonized := fifelse(keep_variant, kgp_variant_id, NA_character_)]
    merged[, flip_beta_for_audit := match_type %chin% c("swap", "complement_swap")]
    merged[is.na(flip_beta_for_audit), flip_beta_for_audit := FALSE]
    merged[, c("comp_A1", "comp_A2") := NULL]
    merged[]
}

caqtl_kgp_compute_ld_from_plink_raw <- function(raw_path, subset_bim_path) {
    if (!file.exists(raw_path)) {
        stop(sprintf("PLINK additive raw genotype file not found: %s", raw_path))
    }
    bim <- caqtl_kgp_read_bim(subset_bim_path)
    raw <- fread(raw_path, na.strings = c("NA", "NaN", "nan"))
    if (ncol(raw) <= 6L) {
        stop(sprintf("PLINK raw file has no genotype columns: %s", raw_path))
    }
    genotype_cols <- names(raw)[7:ncol(raw)]
    raw_variant_ids <- sub("_[^_]+$", "", genotype_cols)
    if (anyDuplicated(raw_variant_ids)) {
        stop("PLINK raw genotype columns contain duplicated variant IDs after allele suffix removal.")
    }
    col_map <- data.table(raw_col = genotype_cols, kgp_variant_id = raw_variant_ids)
    col_map <- merge(
        bim[, .(kgp_variant_id, bim_order = seq_len(.N))],
        col_map,
        by = "kgp_variant_id",
        all.x = TRUE,
        sort = FALSE
    )
    if (anyNA(col_map$raw_col)) {
        missing <- col_map[is.na(raw_col), kgp_variant_id]
        stop(sprintf("Missing PLINK raw genotype columns for %d BIM variants, e.g. %s",
                     length(missing), paste(head(missing, 5), collapse = ",")))
    }
    setorder(col_map, bim_order)

    # Use explicit column selection because PLINK raw column names contain ":".
    # The data.table ".." shorthand cannot safely be combined with "$".
    geno <- as.matrix(raw[, col_map$raw_col, with = FALSE])
    storage.mode(geno) <- "numeric"
    for (j in seq_len(ncol(geno))) {
        missing <- is.na(geno[, j])
        if (any(missing)) {
            geno[missing, j] <- mean(geno[, j], na.rm = TRUE)
        }
    }
    centers <- colMeans(geno)
    geno <- sweep(geno, 2, centers, "-")
    sds <- apply(geno, 2, sd)
    keep <- is.finite(sds) & sds > 0
    dropped <- col_map$kgp_variant_id[!keep]
    if (!any(keep)) {
        stop("All PLINK raw genotype columns have zero or invalid variance.")
    }
    geno <- sweep(geno[, keep, drop = FALSE], 2, sds[keep], "/")
    ld <- crossprod(geno) / (nrow(geno) - 1)
    ld <- as.matrix(ld)
    rownames(ld) <- col_map$kgp_variant_id[keep]
    colnames(ld) <- col_map$kgp_variant_id[keep]
    attr(ld, "dropped_zero_variance") <- dropped
    ld
}
