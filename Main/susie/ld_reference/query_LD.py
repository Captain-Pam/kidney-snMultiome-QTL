#!/usr/bin/env python
"""Subset an LD block to a set of query variants.

Reads one LD block (``<prefix>.gz`` with the variant metadata and
``<prefix>.npz`` with the upper-triangular correlation matrix) and writes the
dense correlation matrix restricted to the query variants, with
``chr:pos:A1:A2`` row and column labels.

The query table lists each variant under both allele orientations, because the
reference panel's own orientation is not known in advance. The column names
holding the two orientations are given by --id-cols; the panel-neutral default
is ``panel_id1,panel_id2``, and the legacy ``hg19_id1,hg19_id2`` names are
accepted as a fallback.

The variant coordinates must already be in the panel's genome build; no
coordinates are converted here or by the callers.
"""

import argparse
import os

import pandas as pd
import scipy.sparse as sparse

LEGACY_ID_COLS = ('hg19_id1', 'hg19_id2')


def load_ld_npz(ld_prefix):

    # load the SNPs metadata
    gz_file = '%s.gz' % (ld_prefix)
    df_ld_snps = pd.read_table(gz_file, sep=r'\s+')
    df_ld_snps.rename(columns={'rsid': 'SNP', 'chromosome': 'CHR', 'position': 'BP',
                               'allele1': 'A1', 'allele2': 'A2'},
                      inplace=True, errors='ignore')
    for col in ('SNP', 'CHR', 'BP', 'A1', 'A2'):
        assert col in df_ld_snps.columns, '%s has no %s column' % (gz_file, col)
    df_ld_snps.index = (df_ld_snps['CHR'].astype(str) + '.' + df_ld_snps['BP'].astype(str)
                        + '.' + df_ld_snps['A1'] + '.' + df_ld_snps['A2'])

    # load the LD matrix
    npz_file = '%s.npz' % (ld_prefix)
    if not os.path.exists(npz_file):
        npz_file = '%s.npz2' % (ld_prefix)
    try:
        R = sparse.load_npz(npz_file).toarray()
        R += R.T
    except ValueError:
        raise IOError('Corrupt file: %s' % (npz_file))

    df_R = pd.DataFrame(R, index=df_ld_snps.index, columns=df_ld_snps.index)
    return df_R, df_ld_snps


def resolve_id_cols(tmp_snps, requested):
    cols = [c.strip() for c in requested.split(',') if c.strip()]
    if all(c in tmp_snps.columns for c in cols):
        return cols
    if all(c in tmp_snps.columns for c in LEGACY_ID_COLS):
        return list(LEGACY_ID_COLS)
    raise SystemExit(
        'query table has none of the expected id columns: %s (or the legacy %s). '
        'Columns present: %s' % (cols, list(LEGACY_ID_COLS), list(tmp_snps.columns)))


def main():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--ld_prefix", type=str, required=True,
                        help="prefix of the LD block files (<prefix>.gz and <prefix>.npz)")
    parser.add_argument("--input_file", type=str, default='tmp_snps.csv',
                        help="query variant table (default: %(default)s)")
    parser.add_argument("--output_file", type=str, default='ld_m_tmp.csv',
                        help="output correlation matrix CSV (default: %(default)s)")
    parser.add_argument("--id-cols", dest='id_cols', type=str, default='panel_id1,panel_id2',
                        help="comma-separated columns holding the two allele "
                             "orientations of each query variant (default: %(default)s)")

    args = parser.parse_args()

    tmp_snps = pd.read_csv(args.input_file)
    id_cols = resolve_id_cols(tmp_snps, args.id_cols)

    df_R, df_ld_snps = load_ld_npz(args.ld_prefix)
    # 'chr1.12345.A.G' -> 'chr1:12345:A:G'. regex=False is explicit because a
    # bare '.' as a regular expression would match every character.
    df_ld_snps.index = 'chr' + df_ld_snps.index.str.replace('.', ':', regex=False)
    df_R.index = df_R.columns = df_ld_snps.index

    df_ld_snps = df_ld_snps.loc[~df_ld_snps['BP'].duplicated(), :]  # drop multi-allelic sites
    keep = df_ld_snps.index.isin(tmp_snps[id_cols[0]])
    for col in id_cols[1:]:
        keep = keep | df_ld_snps.index.isin(tmp_snps[col])
    df_ld_snps = df_ld_snps.loc[keep, :]

    ld_m = df_R.loc[df_ld_snps.index, df_ld_snps.index]
    ld_m.to_csv(args.output_file)


if __name__ == "__main__":
    main()
