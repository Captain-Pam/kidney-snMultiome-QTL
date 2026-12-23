#!/usr/bin/env python
# 1_0_2_collect_mesc_peak_bed_summary.py
# Purpose: collect per-celltype MESC peak BED summaries into one combined table.
# Input:
#   - 13_mesc/0_peak_bed/{celltype}.peak_bed_summary.tsv
# Output:
#   - 13_mesc/0_peak_bed/peak_bed_summary.tsv
# Example:
#   python 1_0_2_collect_mesc_peak_bed_summary.py

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

import importlib.util

# Paths come from the environment; see config.sh for the full list and defaults.
def mesc_path(name: str) -> str:
    value = os.environ.get(name)
    if not value:
        raise SystemExit(f"{name} is not set. Source config.sh, or set it yourself.")
    return value

ROOT_RESULT_DIR = Path(
    mesc_path("MESC_CAQTL_DIR") + "/13_mesc"
)
DEFAULT_OUTDIR = ROOT_RESULT_DIR / "0_peak_bed"


def load_prepare_module():
    script_path = Path(__file__).resolve().parent / "1_0_prepare_mesc_peak_bed.py"
    spec = importlib.util.spec_from_file_location("prepare_mesc_peak_bed", script_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Collect per-celltype peak BED summary files into one combined table."
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=DEFAULT_OUTDIR,
        help="Directory containing {celltype}.peak_bed_summary.tsv files.",
    )
    return parser.parse_args()


def main() -> None:
    args = parse_args()
    module = load_prepare_module()
    records = module.collect_celltype_summary_records(args.outdir)
    if not records:
        raise ValueError(f"No per-celltype summary files found in {args.outdir}")

    summary_path = args.outdir / "peak_bed_summary.tsv"
    pd.DataFrame.from_records(records).to_csv(summary_path, sep="\t", index=False)
    print(f"Saved summary: {summary_path}")
    print(f"Rows: {len(records)}")


if __name__ == "__main__":
    main()
