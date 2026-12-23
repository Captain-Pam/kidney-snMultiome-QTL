#!/usr/bin/env python
# 1_0_prepare_mesc_peak_bed.py
# Purpose: prepare genome-wide normalized peak BED files for caQTL MESC by
#          converting processed peak count matrices into GTEx-style quantitative
#          phenotypes.
# Input:
#   - 6_pipeline_data/1_processed_data/{celltype}_mtx_peaks_samples.txt
#   - 6_pipeline_data/{celltype}_peaks/samples.qc.txt
#   - 6_pipeline_data/1_processed_data/covariates/{celltype}_covariates_peer2.txt
#   - study genotype FAM file
# Output:
#   - 13_mesc/0_peak_bed/{celltype}.mesc_peak.bed.gz
#   - 13_mesc/0_peak_bed/peak_bed_summary.tsv
# Example:
#   python 1_0_prepare_mesc_peak_bed.py --celltype TAL
#   python 1_0_prepare_mesc_peak_bed.py --all

from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
import qtl.io
import qtl.norm

# Paths come from the environment; see config.sh for the full list and defaults.
def mesc_path(name: str) -> str:
    value = os.environ.get(name)
    if not value:
        raise SystemExit(f"{name} is not set. Source config.sh, or set it yourself.")
    return value

ROOT_RESULT_DIR = Path(
    mesc_path("MESC_CAQTL_DIR") + "/13_mesc"
)
PIPELINE_DIR = Path(
    mesc_path("MESC_CAQTL_DIR") + "/6_pipeline_data"
)
MATRIX_DIR = PIPELINE_DIR / "1_processed_data"
COVARIATE_DIR = PIPELINE_DIR / "1_processed_data" / "covariates"
DEFAULT_OUTDIR = ROOT_RESULT_DIR / "0_peak_bed"
DEFAULT_FAM = Path(
    mesc_path("MESC_GENOTYPE_DIR") + "/4_Final_3/plink/3_final_QCed.fam"
)
ALL_CELLTYPES = [
    "CNT_CD_PC",
    "DCT",
    "DTL_ATL",
    "EC",
    "IC",
    "Immune",
    "PEC",
    "PTS",
    "injPT",
    "Podocyte",
    "Stromal",
    "TAL",
]
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}
PEAK_PATTERN = re.compile(r"^(chr[^:]+):(\d+)-(\d+)$")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Prepare normalized peak BED files for caQTL MESC."
    )
    parser.add_argument(
        "--celltype",
        default="",
        help="One cell type to process. Ignored when --all is set.",
    )
    parser.add_argument(
        "--all",
        action="store_true",
        help="Process all supported cell types.",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=DEFAULT_OUTDIR,
        help="Output directory for normalized peak BED files.",
    )
    parser.add_argument(
        "--fam",
        type=Path,
        default=DEFAULT_FAM,
        help="FAM file used to retain genotype-matched samples.",
    )
    parser.add_argument(
        "--mode",
        choices=["qn", "tmm"],
        default="tmm",
        help="Normalization mode. tmm is the default; qn remains available for compatibility checks.",
    )
    parser.add_argument(
        "--sample-frac-threshold",
        type=float,
        default=0.2,
        help="Minimum sample fraction required for both count and CPM thresholds.",
    )
    parser.add_argument(
        "--count-threshold",
        type=float,
        default=6.0,
        help="Minimum count threshold for peak filtering.",
    )
    parser.add_argument(
        "--cpm-threshold",
        type=float,
        default=0.1,
        help="Minimum CPM threshold for peak filtering.",
    )
    return parser


def parse_args_from_list(argv: list[str]) -> argparse.Namespace:
    return build_parser().parse_args(argv)


def parse_args() -> argparse.Namespace:
    return build_parser().parse_args()


def resolve_celltypes(celltype: str, run_all: bool) -> list[str]:
    if run_all:
        return ALL_CELLTYPES
    if not celltype:
        raise ValueError("Please provide --celltype or set --all")
    if celltype not in ALL_CELLTYPES:
        raise ValueError(f"Unsupported cell type: {celltype}")
    return [celltype]


def read_sample_lines(path: Path) -> list[str]:
    with path.open() as handle:
        return [line.strip() for line in handle if line.strip()]


def read_fam_sample_ids(path: Path) -> list[str]:
    fam_df = pd.read_csv(path, sep=r"\s+", header=None, usecols=[1])
    return fam_df.iloc[:, 0].astype(str).tolist()


def resolve_keep_samples(
    matrix_samples: list[str],
    qc_samples: list[str],
    covariate_samples: list[str],
    fam_samples: list[str],
) -> list[str]:
    keep_set = set(qc_samples) & set(covariate_samples) & set(fam_samples)
    return [sample for sample in matrix_samples if sample in keep_set]


def read_processed_peak_matrix(path: Path) -> pd.DataFrame:
    peak_df = pd.read_csv(path, sep="\t", index_col=0)
    peak_df.index = peak_df.index.astype(str)
    peak_df.columns = peak_df.columns.astype(str)
    return peak_df


def compute_cpm(counts_df: pd.DataFrame) -> pd.DataFrame:
    library_sizes = counts_df.sum(axis=0)
    if (library_sizes <= 0).any():
        bad_samples = library_sizes[library_sizes <= 0].index.tolist()
        raise ValueError(f"Non-positive library sizes detected: {', '.join(bad_samples)}")
    return counts_df.divide(library_sizes, axis=1) * 1e6


def build_filter_mask(
    counts_df: pd.DataFrame,
    cpm_df: pd.DataFrame,
    sample_frac_threshold: float,
    count_threshold: float,
    cpm_threshold: float,
) -> pd.Series:
    if counts_df.shape != cpm_df.shape:
        raise ValueError("counts_df and cpm_df must have the same shape")
    sample_cutoff = sample_frac_threshold * counts_df.shape[1]
    count_pass = (counts_df >= count_threshold).sum(axis=1) >= sample_cutoff
    cpm_pass = (cpm_df >= cpm_threshold).sum(axis=1) >= sample_cutoff
    return count_pass & cpm_pass


def normalize_peak_matrix(
    counts_df: pd.DataFrame,
    cpm_df: pd.DataFrame,
    filter_mask: pd.Series,
    mode: str,
) -> pd.DataFrame:
    if not filter_mask.any():
        raise ValueError("No peaks passed the filtering thresholds")
    if mode == "tmm":
        tmm_df = qtl.norm.edger_cpm(counts_df, normalized_lib_sizes=True)
        return qtl.norm.inverse_normal_transform(tmm_df.loc[filter_mask])
    if mode == "qn":
        qn_df = qtl.norm.normalize_quantiles(cpm_df.loc[filter_mask])
        return qtl.norm.inverse_normal_transform(qn_df)
    raise ValueError(f"Unsupported normalization mode: {mode}")


def peak_sort_key(chrom: str) -> tuple[int, str]:
    if chrom in AUTOSOMES:
        return (int(chrom.replace("chr", "")), chrom)
    return (10**9, chrom)


def build_bed_dataframe(norm_df: pd.DataFrame) -> pd.DataFrame:
    records: list[dict[str, object]] = []
    for peak_id in norm_df.index.astype(str):
        match = PEAK_PATTERN.match(peak_id)
        if match is None:
            raise ValueError(f"Malformed peak ID: {peak_id}")
        chrom, start_text, end_text = match.groups()
        start = int(start_text)
        end = int(end_text)
        if chrom not in AUTOSOMES:
            continue
        if end <= start:
            raise ValueError(f"Peak end must be greater than start: {peak_id}")
        records.append(
            {
                "#chr": chrom,
                "start": start,
                "end": end,
                "gene_id": peak_id,
            }
        )

    if not records:
        raise ValueError("No autosomal peaks remained after BED conversion")

    meta_df = pd.DataFrame.from_records(records).set_index("gene_id")
    bed_df = pd.concat([meta_df, norm_df.loc[meta_df.index]], axis=1)
    chrom_order = bed_df["#chr"].map(lambda chrom: peak_sort_key(chrom)[0])
    bed_df = bed_df.assign(_chrom_order=chrom_order)
    bed_df = bed_df.sort_values(by=["_chrom_order", "start", "end", "#chr"]).drop(
        columns="_chrom_order"
    )
    bed_df["gene_id"] = bed_df.index
    bed_df = bed_df[["#chr", "start", "end", "gene_id"] + norm_df.columns.tolist()]
    return bed_df


def process_celltype(
    celltype: str,
    fam_samples: list[str],
    outdir: Path,
    mode: str,
    sample_frac_threshold: float,
    count_threshold: float,
    cpm_threshold: float,
) -> dict[str, object]:
    matrix_file = MATRIX_DIR / f"{celltype}_mtx_peaks_samples.txt"
    qc_file = PIPELINE_DIR / f"{celltype}_peaks" / "samples.qc.txt"
    covariate_file = COVARIATE_DIR / f"{celltype}_covariates_peer2.txt"
    out_file = outdir / f"{celltype}.mesc_peak.bed.gz"

    counts_df = read_processed_peak_matrix(matrix_file)
    matrix_samples = counts_df.columns.astype(str).tolist()
    qc_samples = read_sample_lines(qc_file)
    covariate_samples = pd.read_csv(covariate_file, sep="\t", usecols=["ID"])["ID"].astype(str).tolist()
    keep_samples = resolve_keep_samples(
        matrix_samples=matrix_samples,
        qc_samples=qc_samples,
        covariate_samples=covariate_samples,
        fam_samples=fam_samples,
    )
    if not keep_samples:
        raise ValueError(f"No retained samples for {celltype}")

    counts_df = counts_df.loc[:, keep_samples]
    cpm_df = compute_cpm(counts_df)
    filter_mask = build_filter_mask(
        counts_df=counts_df,
        cpm_df=cpm_df,
        sample_frac_threshold=sample_frac_threshold,
        count_threshold=count_threshold,
        cpm_threshold=cpm_threshold,
    )
    norm_df = normalize_peak_matrix(
        counts_df=counts_df,
        cpm_df=cpm_df,
        filter_mask=filter_mask,
        mode=mode,
    )
    bed_df = build_bed_dataframe(norm_df)
    qtl.io.write_bed(bed_df, str(out_file))

    return {
        "celltype": celltype,
        "input_peaks": int(counts_df.shape[0]),
        "input_samples": int(len(matrix_samples)),
        "retained_samples": int(len(keep_samples)),
        "filtered_peaks": int(filter_mask.sum()),
        "bed_peaks": int(bed_df.shape[0]),
        "mode": mode,
        "out_file": str(out_file),
    }


def write_summary_outputs(
    summary_records: list[dict[str, object]],
    outdir: Path,
    write_combined_summary: bool,
) -> None:
    if not summary_records:
        raise ValueError("summary_records must not be empty")

    for record in summary_records:
        celltype_path = outdir / f"{record['celltype']}.peak_bed_summary.tsv"
        pd.DataFrame.from_records([record]).to_csv(celltype_path, sep="\t", index=False)

    if write_combined_summary:
        combined_path = outdir / "peak_bed_summary.tsv"
        summary_df = pd.DataFrame.from_records(summary_records)
        summary_df.to_csv(combined_path, sep="\t", index=False)


def collect_celltype_summary_records(outdir: Path) -> list[dict[str, object]]:
    summary_paths = sorted(outdir.glob("*.peak_bed_summary.tsv"))
    records: list[dict[str, object]] = []
    for summary_path in summary_paths:
        if summary_path.name == "peak_bed_summary.tsv":
            continue
        summary_df = pd.read_csv(summary_path, sep="\t")
        if summary_df.shape[0] != 1:
            raise ValueError(f"Expected one-row summary file: {summary_path}")
        records.append(summary_df.iloc[0].to_dict())
    return records


def main() -> None:
    args = parse_args()
    celltypes = resolve_celltypes(args.celltype, args.all)
    fam_samples = read_fam_sample_ids(args.fam)
    args.outdir.mkdir(parents=True, exist_ok=True)

    summary_records = []
    print(f"Output directory: {args.outdir}")
    print(f"Normalization mode: {args.mode}")
    print(f"Cell types: {', '.join(celltypes)}")

    for celltype in celltypes:
        print(f"\nProcessing {celltype} ...")
        record = process_celltype(
            celltype=celltype,
            fam_samples=fam_samples,
            outdir=args.outdir,
            mode=args.mode,
            sample_frac_threshold=args.sample_frac_threshold,
            count_threshold=args.count_threshold,
            cpm_threshold=args.cpm_threshold,
        )
        summary_records.append(record)
        print(
            "  peaks input={input_peaks} filtered={filtered_peaks} bed={bed_peaks} "
            "samples retained={retained_samples}".format(**record)
        )
        print(f"  saved: {record['out_file']}")

    write_combined_summary = len(celltypes) > 1
    write_summary_outputs(
        summary_records=summary_records,
        outdir=args.outdir,
        write_combined_summary=write_combined_summary,
    )

    if write_combined_summary:
        print(f"\nSaved summary: {args.outdir / 'peak_bed_summary.tsv'}")
    else:
        only_celltype = summary_records[0]["celltype"]
        print(f"\nSaved summary: {args.outdir / f'{only_celltype}.peak_bed_summary.tsv'}")
    print("Done.")


if __name__ == "__main__":
    main()
