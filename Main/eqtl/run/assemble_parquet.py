#!/usr/bin/env python
"""Assemble the final cis-eQTL tables.

Concatenates the per-chromosome nominal pairs, filters to common variants in
the cis window, adds allele info and the gene-level significance from the
permutation pass.

The nominal pass (src/map_nominal.py) is run with a wider window and no MAF
filter, so the cis window and the allele-frequency filter are applied here.
The filter is two-sided on the minor allele frequency, i.e. a variant is kept
when min(af, 1 - af) >= --maf, so that the threshold has the same meaning as
tensorQTL's own `maf_threshold` in the permutation pass (src/map_cis.py).

Inputs (per cell type, from run/run_eqtl.sh):
  <outputs>/<ct>.cis_qtl_pairs.chr<1..22>.parquet   nominal pairs
  <outputs>/<ct>_cis_df.csv                          gene-level q-values
  <bim>                                              REF/ALT alleles
Outputs:
  <all-parquets>/<ct>.parquet   all filtered pairs (+ egene_qval, thresholds)
  <fdr-dir>/<ct>.parquet        significant subset (egene_qval < --fdr)

Run from the eqtl/ directory, or pass the paths explicitly.
"""
import argparse
import glob
import os

import numpy as np
import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--maf', type=float, default=0.05,
                   help='two-sided minor allele frequency threshold, '
                        'keep min(af, 1 - af) >= MAF (default: %(default)s)')
    p.add_argument('--window', type=int, default=250000,
                   help='cis window half-width in bp, keep '
                        '|start_distance| < WINDOW (default: %(default)s)')
    p.add_argument('--fdr', type=float, default=0.1,
                   help='gene-level q-value cutoff for the significant subset '
                        '(default: %(default)s)')
    p.add_argument('--outputs', default='run/outputs',
                   help='directory with the nominal parquets and *_cis_df.csv '
                        '(default: %(default)s)')
    p.add_argument('--bim', default='data/genotype/final_QCed.bim',
                   help='plink .bim with the REF/ALT alleles (default: %(default)s)')
    p.add_argument('--all-parquets', default='run/all_parquets',
                   help='output directory for the filtered pairs (default: %(default)s)')
    p.add_argument('--fdr-dir', default='run/fdr',
                   help='output directory for the significant subset (default: %(default)s)')
    p.add_argument('--chromosomes', default='1-22',
                   help='chromosomes to concatenate, as "1-22" or a comma list '
                        '(default: %(default)s)')
    return p.parse_args()


def parse_chromosomes(spec):
    if '-' in spec and ',' not in spec:
        lo, hi = (int(x) for x in spec.split('-', 1))
        return [str(i) for i in range(lo, hi + 1)]
    return [c.strip() for c in spec.split(',') if c.strip()]


def main():
    args = parse_args()
    chroms = parse_chromosomes(args.chromosomes)

    bim = pd.read_csv(args.bim, header=None, sep='\t')
    bim.columns = ['V%d' % (i + 1) for i in range(6)]
    bim.index = bim['V2']

    cts = sorted(os.path.basename(p).replace('_cis_df.csv', '')
                 for p in glob.glob(os.path.join(args.outputs, '*_cis_df.csv')))
    if not cts:
        raise SystemExit('no *_cis_df.csv found under %s' % args.outputs)

    os.makedirs(args.all_parquets, exist_ok=True)
    os.makedirs(args.fdr_dir, exist_ok=True)

    for ct in cts:
        out = pd.concat(
            [pd.read_parquet(os.path.join(
                args.outputs, '%s.cis_qtl_pairs.chr%s.parquet' % (ct, c))) for c in chroms],
            axis=0,
        )

        # Two-sided MAF: 'af' is the ALT allele frequency, so a one-sided
        # 'af >= maf' would also keep variants with af > 1 - maf, whose minor
        # allele frequency is below the threshold.
        maf = np.minimum(out['af'].to_numpy(), 1.0 - out['af'].to_numpy())
        out = out.loc[(maf >= args.maf) & (out['start_distance'].abs() < args.window), :]

        out['A1'] = bim.loc[out['variant_id'], 'V5'].values
        out['A2'] = bim.loc[out['variant_id'], 'V6'].values

        map_cis = pd.read_csv(os.path.join(args.outputs, '%s_cis_df.csv' % ct), index_col=0)
        out['egene_qval'] = map_cis.loc[out['phenotype_id'], 'qval'].values
        out['pval_nominal_threshold'] = map_cis.loc[out['phenotype_id'], 'pval_nominal_threshold'].values

        out.to_parquet(os.path.join(args.all_parquets, '%s.parquet' % ct))
        out.loc[out['egene_qval'] < args.fdr, :].to_parquet(
            os.path.join(args.fdr_dir, '%s.parquet' % ct))
        print('%s\t%d pairs' % (ct, len(out)))


if __name__ == '__main__':
    main()
