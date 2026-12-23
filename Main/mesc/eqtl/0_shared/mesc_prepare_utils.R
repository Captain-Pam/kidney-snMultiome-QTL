#!/usr/bin/env Rscript
# Purpose: shared helper functions for the final public-reference and MESC preparation scripts.
# Input: sourced by downstream R scripts
# Output: helper functions in the calling environment
# Example:
#   source("${MESC_CODE_DIR}/eqtl/0_shared/mesc_prepare_utils.R")

is_palindromic_pair <- function(a1, a2) {
  (a1 == "A" & a2 == "T") | (a1 == "T" & a2 == "A") |
    (a1 == "C" & a2 == "G") | (a1 == "G" & a2 == "C")
}

complement_base <- c(A = "T", T = "A", C = "G", G = "C")

complement_allele <- function(x) {
  sapply(x, function(a) {
    bases <- strsplit(a, "")[[1]]
    if (!all(bases %in% names(complement_base))) return(NA_character_)
    paste(complement_base[bases], collapse = "")
  }, USE.NAMES = FALSE)
}

query_odlt_snplocs_by_seqname <- function(snplocs_obj, seqname) {
  get(".snpsBySeqname_ODLT_SNPlocs", envir = asNamespace("BSgenome"))(
    snplocs_obj,
    seqnames = as.character(seqname),
    genome = NULL
  )
}

extract_rsid_coordinate_rows <- function(hit_dt,
                                         chr_col_out = "hg19_chr",
                                         bp_col_out = "hg19_bp",
                                         rsid_col = "RefSNP_id",
                                         seq_col = "seqnames",
                                         pos_col = "pos") {
  hit_dt <- as.data.table(copy(hit_dt))
  if (nrow(hit_dt) == 0L) {
    out <- data.table(rsid = character())
    out[, (chr_col_out) := integer()]
    out[, (bp_col_out) := integer()]
    return(out)
  }

  hit_dt[, rsid := as.character(get(rsid_col))]
  hit_dt[!startsWith(rsid, "rs"), rsid := paste0("rs", rsid)]
  hit_dt[, chr_num := as.integer(sub("^chr", "", as.character(get(seq_col))))]
  hit_dt[, bp_num := as.integer(get(pos_col))]
  hit_dt <- hit_dt[!is.na(rsid) & nzchar(rsid) & !is.na(chr_num) & !is.na(bp_num)]

  out <- unique(hit_dt[, .(rsid, chr_num, bp_num)])
  data.table::setnames(out, c("chr_num", "bp_num"), c(chr_col_out, bp_col_out))
  out[]
}

resolve_unique_hg19_coords_by_rsid <- function(coord_dt) {
  coord_dt <- as.data.table(copy(coord_dt))
  if (nrow(coord_dt) == 0L) {
    return(data.table(
      rsid = character(),
      hg19_chr = integer(),
      hg19_bp = integer(),
      hg19_match_type = character()
    ))
  }

  coord_dt <- coord_dt[
    !is.na(rsid) & nzchar(rsid) &
      !is.na(hg19_chr) & !is.na(hg19_bp) &
      hg19_chr %in% 1:22
  ]
  if (nrow(coord_dt) == 0L) {
    return(data.table(
      rsid = character(),
      hg19_chr = integer(),
      hg19_bp = integer(),
      hg19_match_type = character()
    ))
  }

  coord_dt <- unique(coord_dt[, .(rsid, hg19_chr = as.integer(hg19_chr), hg19_bp = as.integer(hg19_bp))])
  coord_dt[, {
    if (.N == 1L) {
      .(hg19_chr = hg19_chr, hg19_bp = hg19_bp, hg19_match_type = "unique")
    } else {
      .(hg19_chr = NA_integer_, hg19_bp = NA_integer_, hg19_match_type = "ambiguous")
    }
  }, by = rsid]
}

backfill_public_ref_hg19_coords_by_rsid <- function(public_ref_dt,
                                                    checked_hg19_dt,
                                                    chr_col = "hg19_chr",
                                                    bp_col = "hg19_bp") {
  public_ref_dt <- as.data.table(copy(public_ref_dt))
  checked_hg19_dt <- as.data.table(copy(checked_hg19_dt))

  if (nrow(public_ref_dt) == 0L) return(public_ref_dt)

  public_ref_dt[, c(chr_col, bp_col) := .(NA_integer_, NA_integer_)]
  if (nrow(checked_hg19_dt) == 0L) {
    return(public_ref_dt[])
  }

  checked_hg19_dt <- unique(checked_hg19_dt[, .(
    rsid = as.character(rsid),
    checked_chr = as.integer(hg19_chr),
    checked_bp = as.integer(hg19_bp),
    hg19_match_type = as.character(hg19_match_type)
  )])
  checked_hg19_dt <- checked_hg19_dt[hg19_match_type == "unique"]
  if (nrow(checked_hg19_dt) == 0L) {
    return(public_ref_dt[])
  }

  data.table::setkey(checked_hg19_dt, rsid)
  public_ref_dt[checked_hg19_dt, on = "rsid", c(chr_col, bp_col) := .(i.checked_chr, i.checked_bp)]
  public_ref_dt[]
}

build_mesc_h2med_sumstats <- function(gwas_dt,
                                      snp_col = "SNP",
                                      beta_col = "BETA",
                                      se_col = "SE",
                                      n_col = "N",
                                      p_col = "P") {
  # Standard path for harmonized GWAS tables where the signed effect is known.
  # This function computes Z first, then delegates all downstream filtering and
  # deduplication to the shared Z-based helper.
  dt <- as.data.table(copy(gwas_dt))
  if (nrow(dt) == 0L) {
    return(data.table(SNP = character(), Z = numeric(), N = numeric()))
  }

  required_cols <- c(snp_col, beta_col, se_col, n_col)
  missing_cols <- setdiff(required_cols, names(dt))
  if (length(missing_cols) > 0L) {
    stop(sprintf(
      "Missing required GWAS columns: %s",
      paste(missing_cols, collapse = ", ")
    ), call. = FALSE)
  }

  keep_cols <- unique(c(required_cols, p_col))
  keep_cols <- keep_cols[keep_cols %in% names(dt)]
  dt <- dt[, ..keep_cols]

  data.table::setnames(dt, snp_col, "SNP")
  data.table::setnames(dt, beta_col, "BETA")
  data.table::setnames(dt, se_col, "SE")
  data.table::setnames(dt, n_col, "N")
  if (p_col %in% keep_cols) {
    data.table::setnames(dt, p_col, "P")
  } else {
    dt[, P := NA_real_]
  }

  dt[, SNP := as.character(SNP)]
  dt[, BETA := as.numeric(BETA)]
  dt[, SE := as.numeric(SE)]
  dt[, N := as.numeric(N)]
  dt[, P := as.numeric(P)]
  dt <- dt[
    !is.na(SNP) & nzchar(SNP) &
      !is.na(BETA) &
      !is.na(SE) & SE > 0 &
      !is.na(N) & N > 0
  ]
  if (nrow(dt) == 0L) {
    return(data.table(SNP = character(), Z = numeric(), N = numeric()))
  }

  dt[, Z := BETA / SE]
  build_mesc_h2med_sumstats_from_z(
    dt,
    snp_col = "SNP",
    z_col = "Z",
    n_col = "N",
    p_col = "P"
  )
}

build_mesc_h2med_sumstats_from_z <- function(gwas_dt,
                                             snp_col = "SNP",
                                             z_col = "Z",
                                             n_col = "N",
                                             p_col = NULL,
                                             chisq_col = NULL) {
  # MESC `--h2med` only needs SNP / Z / N. This helper standardizes different
  # upstream tables to that schema and resolves duplicated rsIDs consistently.
  dt <- as.data.table(copy(gwas_dt))
  if (nrow(dt) == 0L) {
    return(data.table(SNP = character(), Z = numeric(), N = numeric()))
  }

  required_cols <- c(snp_col, z_col, n_col)
  missing_cols <- setdiff(required_cols, names(dt))
  if (length(missing_cols) > 0L) {
    stop(sprintf(
      "Missing required GWAS columns: %s",
      paste(missing_cols, collapse = ", ")
    ), call. = FALSE)
  }

  keep_cols <- unique(c(required_cols, p_col, chisq_col))
  keep_cols <- keep_cols[!is.na(keep_cols) & nzchar(keep_cols)]
  keep_cols <- keep_cols[keep_cols %in% names(dt)]
  dt <- dt[, ..keep_cols]

  data.table::setnames(dt, snp_col, "SNP")
  data.table::setnames(dt, z_col, "Z")
  data.table::setnames(dt, n_col, "N")
  if (!is.null(p_col) && p_col %in% keep_cols) {
    data.table::setnames(dt, p_col, "P")
  } else {
    dt[, P := NA_real_]
  }
  if (!is.null(chisq_col) && chisq_col %in% keep_cols) {
    data.table::setnames(dt, chisq_col, "CHISQ")
  } else {
    dt[, CHISQ := NA_real_]
  }

  dt[, SNP := as.character(SNP)]
  dt[, Z := as.numeric(Z)]
  dt[, N := as.numeric(N)]
  dt[, P := as.numeric(P)]
  dt[, CHISQ := as.numeric(CHISQ)]
  dt <- dt[
    !is.na(SNP) & nzchar(SNP) &
      !is.na(Z) & is.finite(Z) &
      !is.na(N) & N > 0
  ]
  if (nrow(dt) == 0L) {
    return(data.table(SNP = character(), Z = numeric(), N = numeric()))
  }

  if (all(is.na(dt$CHISQ))) {
    dt[, CHISQ := Z^2]
  }
  dt[, absZ := abs(Z)]

  # When one rsID appears multiple times, keep the row with the strongest
  # evidence. Use P first when available, otherwise CHISQ / |Z| as fallback.
  data.table::setorderv(
    dt,
    cols = c("P", "CHISQ", "absZ", "SNP"),
    order = c(1L, -1L, -1L, 1L),
    na.last = TRUE
  )
  dt <- dt[!duplicated(SNP)]
  data.table::setorderv(dt, "SNP")
  dt[, .(SNP, Z, N)]
}

read_ckdgen_effect_table <- function(path) {
  # CKDGen text files are space-delimited and may contain blank RSID values in
  # the third field. Raw fread() can stop early on such files, so first rewrite
  # them into a tab-delimited stream with an explicit empty RSID column.
  if (!file.exists(path)) {
    stop(sprintf("CKDGen effect table does not exist: %s", path), call. = FALSE)
  }

  input_cmd <- if (grepl("\\.gz$", path, ignore.case = TRUE)) "zcat" else "cat"
  awk_cmd <- sprintf(
    paste(
      "%s %s | awk 'BEGIN{OFS=\"\\t\"}",
      "NR==1 {print \"Chr\",\"Pos_b37\",\"RSID\",\"Allele1\",\"Allele2\",\"Freq1\",\"Effect\",\"StdErr\",\"P-value\",\"n_total_sum\"; next}",
      "NF==10 {print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10; next}",
      "NF==9 {print $1,$2,\"\",$3,$4,$5,$6,$7,$8,$9; next}'"
    ),
    input_cmd,
    shQuote(path)
  )

  fread(
    cmd = awk_cmd,
    sep = "\t",
    header = TRUE,
    na.strings = c("", "NA"),
    showProgress = FALSE
  )
}

extract_opengwas_vcf_sample_size <- function(vcf_path) {
  # OpenGWAS harmonized VCFs store study-level sample size in the ##SAMPLE
  # metadata line rather than the body. Prefer TotalCases + TotalControls when
  # both are present; otherwise fall back to TotalSamples.
  con <- gzfile(vcf_path, open = "rt")
  on.exit(close(con), add = TRUE)

  header_lines <- character()
  repeat {
    line <- readLines(con, n = 1L)
    if (length(line) == 0L) break
    header_lines <- c(header_lines, line)
    if (startsWith(line, "#CHROM")) break
  }

  sample_line <- header_lines[startsWith(header_lines, "##SAMPLE=<")]
  if (length(sample_line) == 0L) {
    stop(sprintf("No ##SAMPLE metadata line found in %s", vcf_path), call. = FALSE)
  }

  sample_line <- sample_line[1]
  sample_line <- sub("^##SAMPLE=<", "", sample_line)
  sample_line <- sub(">$", "", sample_line)
  fields <- strsplit(sample_line, ",", fixed = TRUE)[[1]]
  kv_dt <- data.table(
    field_name = sub("=.*$", "", fields),
    field_value = sub("^[^=]*=", "", fields)
  )

  get_numeric_field <- function(target_name) {
    val <- kv_dt[field_name == target_name, field_value][1]
    if (length(val) == 0L || is.na(val) || !nzchar(val)) return(NA_real_)
    as.numeric(val)
  }

  total_cases <- get_numeric_field("TotalCases")
  total_controls <- get_numeric_field("TotalControls")
  total_samples <- get_numeric_field("TotalSamples")

  if (!is.na(total_cases) && !is.na(total_controls)) {
    return(total_cases + total_controls)
  }
  if (!is.na(total_samples)) {
    return(total_samples)
  }
  if (!is.na(total_controls)) {
    return(total_controls)
  }
  if (!is.na(total_cases)) {
    return(total_cases)
  }

  stop(sprintf("Could not recover study-level sample size from %s", vcf_path), call. = FALSE)
}

build_mesc_h2med_sumstats_from_opengwas_vcf <- function(vcf_path) {
  # The OpenGWAS VCF body stores ES/SE inside the per-study SAMPLE field. Read
  # those three values, recover one study-level N from the header, then convert
  # to the standard MESC SNP / Z / N schema.
  sample_size <- extract_opengwas_vcf_sample_size(vcf_path)

  vcf_cmd <- sprintf(
    "zcat %s | awk 'BEGIN{FS=\"\\t\"; OFS=\"\\t\"} !/^#/ {split($10,a,\":\"); if (a[1] != \".\" && a[2] != \".\" && a[4] != \".\") print a[4], a[1], a[2]}'",
    shQuote(vcf_path)
  )
  dt <- fread(
    cmd = vcf_cmd,
    header = FALSE,
    col.names = c("SNP", "ES", "SE"),
    showProgress = FALSE
  )
  if (nrow(dt) == 0L) {
    return(data.table(SNP = character(), Z = numeric(), N = numeric()))
  }

  dt[, ES := as.numeric(ES)]
  dt[, SE := as.numeric(SE)]
  dt[, N := sample_size]
  dt[, Z := ES / SE]

  build_mesc_h2med_sumstats_from_z(
    dt,
    snp_col = "SNP",
    z_col = "Z",
    n_col = "N"
  )
}

combine_joint_mesc_annotation_tables <- function(dt_list,
                                                 key_cols,
                                                 require_identical_keys = TRUE,
                                                 fill_value = 0) {
  if (!is.list(dt_list) || length(dt_list) == 0L) {
    stop("dt_list must be a non-empty named list of data.tables", call. = FALSE)
  }
  if (is.null(names(dt_list)) || any(!nzchar(names(dt_list)))) {
    stop("dt_list must be a named list so annotation columns can be prefixed by cell type", call. = FALSE)
  }

  dt_list <- lapply(dt_list, function(x) as.data.table(copy(x)))
  key_cols <- as.character(key_cols)
  if (length(key_cols) == 0L) {
    stop("key_cols must contain at least one key column", call. = FALSE)
  }

  reference_name <- names(dt_list)[1]
  reference_dt <- dt_list[[1]]
  missing_key_cols <- setdiff(key_cols, names(reference_dt))
  if (length(missing_key_cols) > 0L) {
    stop(sprintf(
      "Reference annotation table %s is missing key columns: %s",
      reference_name,
      paste(missing_key_cols, collapse = ", ")
    ), call. = FALSE)
  }

  reference_keys <- reference_dt[, ..key_cols]
  prefixed_dt_list <- vector("list", length(dt_list))
  names(prefixed_dt_list) <- names(dt_list)

  for (i in seq_along(dt_list)) {
    celltype <- names(dt_list)[i]
    dt <- dt_list[[i]]
    missing_cols <- setdiff(key_cols, names(dt))
    if (length(missing_cols) > 0L) {
      stop(sprintf(
        "Annotation table %s is missing key columns: %s",
        celltype,
        paste(missing_cols, collapse = ", ")
      ), call. = FALSE)
    }

    current_keys <- dt[, ..key_cols]
    if (isTRUE(require_identical_keys)) {
      if (nrow(current_keys) != nrow(reference_keys) ||
          !identical(current_keys, reference_keys)) {
        stop(sprintf(
          "All annotation tables must share an identical SNP skeleton; mismatch detected for %s",
          celltype
        ), call. = FALSE)
      }
    }

    value_cols <- setdiff(names(dt), key_cols)
    if (length(value_cols) == 0L) {
      stop(sprintf("Annotation table %s has no annotation columns to combine", celltype), call. = FALSE)
    }

    prefixed_dt <- copy(dt[, c(key_cols, value_cols), with = FALSE])
    setnames(prefixed_dt, value_cols, paste0(celltype, "_", value_cols))
    prefixed_dt_list[[i]] <- prefixed_dt
  }

  if (isTRUE(require_identical_keys)) {
    out <- c(list(reference_keys), lapply(prefixed_dt_list, function(x) x[, setdiff(names(x), key_cols), with = FALSE]))
    out <- unname(out)
    out <- do.call(cbind, out)
    return(out[])
  }

  out <- Reduce(function(x, y) merge(x, y, by = key_cols, all = TRUE, sort = FALSE), prefixed_dt_list)
  value_cols <- setdiff(names(out), key_cols)
  for (col in value_cols) {
    set(out, which(is.na(out[[col]])), col, fill_value)
  }
  data.table::setorderv(out, key_cols)
  out[]
}

combine_joint_mesc_named_vector_list <- function(value_list, celltypes, base_names) {
  if (!is.list(value_list) || length(value_list) == 0L) {
    stop("value_list must be a non-empty list", call. = FALSE)
  }

  celltypes <- as.character(celltypes)
  base_names <- as.character(base_names)
  if (length(celltypes) != length(value_list)) {
    stop("celltypes must have the same length as value_list", call. = FALSE)
  }
  if (length(base_names) == 0L) {
    stop("base_names must contain at least one annotation name", call. = FALSE)
  }

  out_values <- numeric()
  out_names <- character()
  for (i in seq_along(value_list)) {
    values <- as.numeric(value_list[[i]])
    if (length(values) != length(base_names)) {
      stop(sprintf(
        "Vector length for %s does not match the number of annotation names",
        celltypes[i]
      ), call. = FALSE)
    }
    out_values <- c(out_values, values)
    out_names <- c(out_names, paste0(celltypes[i], "_", base_names))
  }

  stats::setNames(out_values, out_names)
}

normalize_public_ref_for_matching <- function(public_ref_dt) {
  dt <- as.data.table(copy(public_ref_dt))
  if (nrow(dt) == 0L) {
    return(data.table(
      vcf_chr = character(),
      vcf_pos = integer(),
      rsid = character(),
      REF = character(),
      ALT = character(),
      hg19_chr_num = integer(),
      hg19_bp = integer()
    ))
  }

  dt <- dt[, .(
    vcf_chr = as.character(hg38_chr),
    vcf_pos = as.integer(hg38_bp),
    rsid = as.character(rsid),
    REF = as.character(REF),
    ALT = as.character(ALT),
    hg19_chr_num = as.integer(hg19_chr),
    hg19_bp = as.integer(hg19_bp)
  )]
  unique(dt)
}

resolve_unique_rsid_by_position <- function(public_ref_dt) {
  dt <- as.data.table(copy(public_ref_dt))
  if (nrow(dt) == 0L) {
    return(data.table(
      vcf_chr = character(),
      vcf_pos = integer(),
      rsid = character(),
      rsid_match_type = character()
    ))
  }

  dt <- dt[!is.na(vcf_chr) & !is.na(vcf_pos) & !is.na(rsid) & nzchar(rsid)]
  if (nrow(dt) == 0L) {
    return(data.table(
      vcf_chr = character(),
      vcf_pos = integer(),
      rsid = character(),
      rsid_match_type = character()
    ))
  }

  dt <- unique(dt[, .(vcf_chr = as.character(vcf_chr), vcf_pos = as.integer(vcf_pos), rsid = as.character(rsid))])
  rsid_pos_counts <- dt[, .(n_pos = uniqueN(paste(vcf_chr, vcf_pos, sep = ":"))), by = rsid]
  dt <- dt[rsid %in% rsid_pos_counts[n_pos == 1L, rsid]]
  if (nrow(dt) == 0L) {
    return(data.table(
      vcf_chr = character(),
      vcf_pos = integer(),
      rsid = character(),
      rsid_match_type = character()
    ))
  }

  dt[, {
    unique_rsid <- unique(rsid)
    if (length(unique_rsid) == 1L) {
      .(rsid = unique_rsid, rsid_match_type = "unique")
    } else {
      .(rsid = NA_character_, rsid_match_type = "ambiguous")
    }
  }, by = .(vcf_chr, vcf_pos)]
}

resolve_rsid_by_position_only <- function(public_ref_dt) {
  dt <- as.data.table(copy(public_ref_dt))
  if (nrow(dt) == 0L) {
    return(data.table(
      vcf_chr = character(),
      vcf_pos = integer(),
      rsid = character(),
      rsid_match_type = character()
    ))
  }

  dt <- dt[!is.na(vcf_chr) & !is.na(vcf_pos) & !is.na(rsid) & nzchar(rsid)]
  if (nrow(dt) == 0L) {
    return(data.table(
      vcf_chr = character(),
      vcf_pos = integer(),
      rsid = character(),
      rsid_match_type = character()
    ))
  }

  dt <- unique(dt[, .(vcf_chr = as.character(vcf_chr), vcf_pos = as.integer(vcf_pos), rsid = as.character(rsid))])
  dt[, {
    unique_rsid <- unique(rsid)
    if (length(unique_rsid) == 1L) {
      .(rsid = unique_rsid, rsid_match_type = "unique")
    } else {
      .(rsid = NA_character_, rsid_match_type = "ambiguous")
    }
  }, by = .(vcf_chr, vcf_pos)]
}

summarize_public_ref_matches <- function(hit_dt, match_type) {
  hit_dt <- as.data.table(copy(hit_dt))
  if (nrow(hit_dt) == 0L) {
    return(data.table(
      variant_id = character(),
      rsid = character(),
      hg19_chr_num = integer(),
      hg19_bp = integer(),
      rsid_match_type = character()
    ))
  }

  hit_dt[, {
    unique_hits <- unique(.SD[, .(rsid, hg19_chr_num, hg19_bp, REF, ALT)])
    if (nrow(unique_hits) == 1L) {
      unique_hits[, .(
        rsid = rsid,
        hg19_chr_num = hg19_chr_num,
        hg19_bp = hg19_bp,
        rsid_match_type = match_type
      )]
    } else {
      data.table(
        rsid = NA_character_,
        hg19_chr_num = NA_integer_,
        hg19_bp = NA_integer_,
        rsid_match_type = "ambiguous"
      )
    }
  }, by = variant_id]
}

match_variants_to_public_ref <- function(snps, public_ref_dt) {
  snps <- as.data.table(copy(snps))
  public_ref_dt <- as.data.table(copy(public_ref_dt))

  if (nrow(snps) == 0L) {
    return(data.table(
      variant_id = character(),
      A1 = character(),
      A2 = character(),
      palindromic = logical(),
      vcf_chr = character(),
      pos_hg38 = integer(),
      hg19_chr_num = integer(),
      hg19_bp = integer(),
      rsid = character(),
      rsid_match_type = character()
    ))
  }

  snps[, input_order := .I]

  candidate_hits <- merge(
    snps[, .(variant_id, A1, A2, palindromic, vcf_chr, pos_hg38)],
    public_ref_dt,
    by.x = c("vcf_chr", "pos_hg38"),
    by.y = c("vcf_chr", "vcf_pos"),
    allow.cartesian = TRUE,
    sort = FALSE
  )

  direct_hits <- candidate_hits[(A1 == ALT & A2 == REF) | (A1 == REF & A2 == ALT)]
  direct_assign <- summarize_public_ref_matches(direct_hits, "direct")

  unmatched_for_complement <- snps[!variant_id %in% direct_assign$variant_id & !palindromic]
  if (nrow(unmatched_for_complement) > 0L) {
    unmatched_for_complement[, A1_comp := complement_allele(A1)]
    unmatched_for_complement[, A2_comp := complement_allele(A2)]
    comp_hits <- merge(
      unmatched_for_complement[!is.na(A1_comp) & !is.na(A2_comp)],
      public_ref_dt,
      by.x = c("vcf_chr", "pos_hg38"),
      by.y = c("vcf_chr", "vcf_pos"),
      allow.cartesian = TRUE,
      sort = FALSE
    )[
      (A1_comp == ALT & A2_comp == REF) | (A1_comp == REF & A2_comp == ALT)
    ]
    comp_assign <- summarize_public_ref_matches(comp_hits, "complement")
  } else {
    comp_assign <- data.table(
      variant_id = character(),
      rsid = character(),
      hg19_chr_num = integer(),
      hg19_bp = integer(),
      rsid_match_type = character()
    )
  }

  rsid_map <- merge(
    direct_assign,
    comp_assign,
    by = "variant_id",
    all = TRUE,
    suffixes = c("_direct", "_comp"),
    sort = FALSE
  )
  rsid_map[, rsid := fifelse(!is.na(rsid_direct), rsid_direct, rsid_comp)]
  rsid_map[, hg19_chr_num := fifelse(!is.na(hg19_chr_num_direct), hg19_chr_num_direct, hg19_chr_num_comp)]
  rsid_map[, hg19_bp := fifelse(!is.na(hg19_bp_direct), hg19_bp_direct, hg19_bp_comp)]
  rsid_map[, rsid_match_type := fifelse(
    !is.na(rsid_match_type_direct),
    rsid_match_type_direct,
    rsid_match_type_comp
  )]
  rsid_map <- rsid_map[, .(variant_id, rsid, hg19_chr_num, hg19_bp, rsid_match_type)]

  snps <- merge(snps, rsid_map, by = "variant_id", all.x = TRUE, sort = FALSE)
  snps[is.na(rsid_match_type), rsid_match_type := "unmatched"]
  setorder(snps, input_order)
  snps[, input_order := NULL]
  snps[]
}

get_celltype_sample_size <- function(celltype, sample_qc, sample_size_col = "samples_ovlp_WGS") {
  hit <- sample_qc[cell_type == celltype]
  if (nrow(hit) != 1) {
    stop(sprintf("Expected exactly one sample size row for cell type %s, found %d", celltype, nrow(hit)))
  }
  size <- as.integer(hit[[sample_size_col]][1])
  if (is.na(size) || size <= 0) {
    stop(sprintf("Invalid sample size for %s from column %s", celltype, sample_size_col))
  }
  size
}

format_expression_bed_for_mesc_indiv <- function(expression_bed_dt) {
  dt <- as.data.table(copy(expression_bed_dt))
  chr_col <- if ("#chr" %in% names(dt)) "#chr" else if ("chr" %in% names(dt)) "chr" else names(dt)[1]
  required_cols <- c(chr_col, "start", "gene_id")
  missing_cols <- setdiff(required_cols, names(dt))
  if (length(missing_cols) > 0L) {
    stop(sprintf(
      "Expression BED is missing required columns: %s",
      paste(missing_cols, collapse = ", ")
    ))
  }

  dt[, CHR := suppressWarnings(as.integer(sub("^chr", "", as.character(get(chr_col)))))]
  # start + 1, not start. The BED start is 0-based and half-open, so a gene whose
  # TSS is at 1-based position p is written as start = p - 1. MESC reads this
  # column as a one-based position and takes the cis window as that position
  # plus or minus 500 kb.
  dt[, TSS := as.integer(start + 1)]
  dt <- dt[CHR %in% 1:22 & !is.na(TSS) & !is.na(gene_id)]

  sample_cols <- setdiff(names(dt), c(chr_col, "start", "end", "gene_id", "CHR", "TSS"))
  out <- dt[, c(list(
    GENE = as.character(gene_id),
    CHR = as.integer(CHR),
    TSS = as.integer(TSS)
  ), .SD), .SDcols = sample_cols]
  out[]
}

sample_wide_covariates_to_sample_rows <- function(cov_dt, feature_col = names(cov_dt)[1], sample_col = "sample_id") {
  dt <- as.data.table(copy(cov_dt))
  if (!feature_col %in% names(dt)) {
    stop(sprintf("Feature column %s not found in covariate table", feature_col))
  }

  value_cols <- setdiff(names(dt), feature_col)
  if (length(value_cols) == 0L) {
    stop("Covariate table has no sample columns")
  }

  setnames(dt, feature_col, "feature_name")
  dt[, feature_name := make.unique(as.character(feature_name))]
  feature_order <- dt[["feature_name"]]
  long_dt <- melt(
    dt,
    id.vars = "feature_name",
    variable.name = sample_col,
    value.name = "value",
    variable.factor = FALSE
  )
  out <- dcast(long_dt, as.formula(sprintf("%s ~ feature_name", sample_col)), value.var = "value")
  wanted_cols <- c(sample_col, feature_order)
  setcolorder(out, wanted_cols[wanted_cols %in% names(out)])
  out[]
}

build_mesc_indiv_covariates <- function(base_cov_dt,
                                        peer_cov_dt,
                                        expression_samples,
                                        fam_ids) {
  base_rows <- sample_wide_covariates_to_sample_rows(base_cov_dt, names(base_cov_dt)[1], "sample_id")
  peer_rows <- sample_wide_covariates_to_sample_rows(peer_cov_dt, names(peer_cov_dt)[1], "sample_id")

  cov_dt <- merge(base_rows, peer_rows, by = "sample_id")
  cov_dt <- cov_dt[sample_id %in% expression_samples & sample_id %in% fam_ids]
  cov_dt[, sample_order := match(sample_id, expression_samples)]
  cov_dt <- cov_dt[!is.na(sample_order)]
  setorder(cov_dt, sample_order)

  cov_dt[, `:=`(FID = sample_id, IID = sample_id)]
  cov_dt[, sample_order := NULL]
  setcolorder(cov_dt, c("FID", "IID", setdiff(names(cov_dt), c("sample_id", "FID", "IID"))))
  cov_dt[, sample_id := NULL]
  cov_dt[]
}

prepare_plink_bim_variants_for_matching <- function(bim_dt) {
  dt <- as.data.table(copy(bim_dt))
  if (ncol(dt) < 6L) {
    stop("PLINK BIM table must have at least 6 columns")
  }

  setnames(dt, names(dt)[1:6], c("CHR", "SNP", "CM", "BP", "A1", "A2"))
  dt[, CHR := as.character(CHR)]
  dt[, CHR := sub("^chr", "", CHR)]
  dt[, A1 := as.character(A1)]
  dt[, A2 := as.character(A2)]

  dt[, .(
    variant_id = as.character(SNP),
    A1 = A1,
    A2 = A2,
    palindromic = is_palindromic_pair(A1, A2),
    vcf_chr = as.character(CHR),
    pos_hg38 = as.integer(BP)
  )]
}

find_duplicated_plink_variant_ids <- function(bim_dt) {
  dt <- as.data.table(copy(bim_dt))
  if (ncol(dt) < 2L) {
    stop("PLINK BIM table must have at least 2 columns")
  }
  setnames(dt, names(dt)[1:2], c("CHR", "SNP"))
  out <- unique(dt[duplicated(SNP) | duplicated(SNP, fromLast = TRUE), .(old_id = as.character(SNP))])
  setorder(out, old_id)
  out[]
}

build_plink_update_name_table <- function(match_dt) {
  dt <- as.data.table(copy(match_dt))
  if (nrow(dt) == 0L) {
    return(data.table(old_id = character(), new_id = character()))
  }

  dt <- dt[
    !is.na(rsid) &
      rsid_match_type %in% c("direct", "complement", "unique"),
    .(old_id = as.character(variant_id), new_id = as.character(rsid))
  ]
  if (nrow(dt) == 0L) {
    return(data.table(old_id = character(), new_id = character()))
  }

  dt <- unique(dt)
  dt <- dt[!duplicated(old_id)]

  dup_new_ids <- unique(dt[duplicated(new_id) | duplicated(new_id, fromLast = TRUE), new_id])
  if (length(dup_new_ids) > 0L) {
    dt <- dt[!new_id %in% dup_new_ids]
  }

  setorder(dt, old_id)
  dt[]
}

match_plink_variants_to_rsid_by_position <- function(plink_variant_dt, public_ref_dt) {
  plink_variant_dt <- as.data.table(copy(plink_variant_dt))
  public_ref_dt <- as.data.table(copy(public_ref_dt))

  if (nrow(plink_variant_dt) == 0L) {
    return(data.table(
      variant_id = character(),
      rsid = character(),
      rsid_match_type = character()
    ))
  }

  rsid_pos_map <- resolve_unique_rsid_by_position(public_ref_dt)
  out <- merge(
    plink_variant_dt[, .(variant_id, vcf_chr, pos_hg38)],
    rsid_pos_map,
    by.x = c("vcf_chr", "pos_hg38"),
    by.y = c("vcf_chr", "vcf_pos"),
    all.x = TRUE,
    sort = FALSE
  )
  out[is.na(rsid_match_type), rsid_match_type := "unmatched"]
  out[, .(variant_id, rsid, rsid_match_type)]
}

match_plink_variants_to_rsid_by_position_only <- function(plink_variant_dt, public_ref_dt) {
  plink_variant_dt <- as.data.table(copy(plink_variant_dt))
  public_ref_dt <- as.data.table(copy(public_ref_dt))

  if (nrow(plink_variant_dt) == 0L) {
    return(data.table(
      variant_id = character(),
      rsid = character(),
      rsid_match_type = character()
    ))
  }

  rsid_pos_map <- resolve_rsid_by_position_only(public_ref_dt)
  out <- merge(
    plink_variant_dt[, .(variant_id, vcf_chr, pos_hg38)],
    rsid_pos_map,
    by.x = c("vcf_chr", "pos_hg38"),
    by.y = c("vcf_chr", "vcf_pos"),
    all.x = TRUE,
    sort = FALSE
  )
  out[is.na(rsid_match_type), rsid_match_type := "unmatched"]
  out[, .(variant_id, rsid, rsid_match_type)]
}

match_plink_variants_to_hg19_by_rsid <- function(bim_dt, public_ref_dt) {
  bim_dt <- as.data.table(copy(bim_dt))
  public_ref_dt <- as.data.table(copy(public_ref_dt))

  if (nrow(bim_dt) == 0L) {
    return(data.table(
      variant_id = character(),
      hg19_chr_num = integer(),
      hg19_bp = integer(),
      transfer_match_type = character()
    ))
  }

  if (ncol(bim_dt) < 6L) {
    stop("PLINK BIM table must have at least 6 columns")
  }

  setnames(bim_dt, names(bim_dt)[1:6], c("CHR", "SNP", "CM", "BP", "A1", "A2"))
  source_dt <- bim_dt[, .(variant_id = as.character(SNP))]

  if (nrow(public_ref_dt) == 0L) {
    out <- unique(source_dt)
    out[, `:=`(
      hg19_chr_num = NA_integer_,
      hg19_bp = NA_integer_,
      transfer_match_type = "unmatched"
    )]
    return(out[])
  }

  ref_dt <- unique(public_ref_dt[, .(
    rsid = as.character(rsid),
    hg19_chr_num = as.integer(hg19_chr_num),
    hg19_bp = as.integer(hg19_bp)
  )])

  rsid_map <- ref_dt[, {
    target_dt <- unique(.SD[, .(hg19_chr_num, hg19_bp)])
    mapped_dt <- target_dt[!is.na(hg19_chr_num) & !is.na(hg19_bp)]

    if (nrow(mapped_dt) == 1L) {
      mapped_dt[, transfer_match_type := "unique"]
      mapped_dt
    } else if (nrow(mapped_dt) > 1L) {
      data.table(
        hg19_chr_num = NA_integer_,
        hg19_bp = NA_integer_,
        transfer_match_type = "ambiguous"
      )
    } else {
      data.table(
        hg19_chr_num = NA_integer_,
        hg19_bp = NA_integer_,
        transfer_match_type = "missing_hg19"
      )
    }
  }, by = rsid]

  out <- merge(
    source_dt,
    rsid_map,
    by.x = "variant_id",
    by.y = "rsid",
    all.x = TRUE,
    sort = FALSE
  )
  out[is.na(transfer_match_type), transfer_match_type := "unmatched"]
  out[, .(variant_id, hg19_chr_num, hg19_bp, transfer_match_type)]
}
