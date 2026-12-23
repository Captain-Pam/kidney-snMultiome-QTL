# Shared format-conversion scripts

Thin wrappers around two third-party tools, kept here because more than one
analysis needs them and neither is specific to any single workflow.

| Script | Wraps | Used by |
|---|---|---|
| `liftover_bed.sh` | UCSC `liftOver` with an hg38-to-hg19 chain | `Main/sldsc` annotation construction |
| `munge_sumstats.sh` | LDSC `munge_sumstats.py` | `Main/sldsc`, and any stage reading LDSC `.sumstats.gz` |

Both read `config.sh` for tool and reference locations and take every path as
a command-line option.

## liftover_bed.sh

Converts every `*.bed.gz` under `--in_dir` and writes sorted, deduplicated
hg19 BED files under `--out_dir`, keeping the relative directory structure.
Unmapped intervals and a per-file mapping count table are written too, so the
loss at conversion is recorded rather than silent.

```sh
bash Main/common/liftover_bed.sh \
    --in_dir data/sldsc/annotations/hg38 \
    --out_dir data/sldsc/annotations/hg19 \
    --out_summary data/sldsc/annotations/manifest/liftover_summary.tsv
```

`--drop_chr_prefix true` is the default, matching the chromosome naming of the
1000 Genomes PLINK reference.

## munge_sumstats.sh

Converts one GWAS table into LDSC `.sumstats.gz`.

```sh
bash Main/common/munge_sumstats.sh \
    --input data/gwas/eGFR_EUR_hg19.tsv.gz \
    --out_prefix data/sldsc/sumstats/eGFR
```

Defaults are `--snp SNP --a1 A1 --a2 A2 --p P --n_col N --signed BETA,0`, where
`A1` is the effect allele and `BETA` the effect estimate for it. Override the
column names for tables that label them differently.

`--merge_alleles` sets the allele reference list and defaults to
`w_hm3.snplist` under `LDSC_REF_DIR`. Note the underscore: the wrapper's own
options all use underscores, and this one is passed through to
`munge_sumstats.py` as its `--merge-alleles`.

This study used GWAS summary statistics already on the hg19 reference, matching
the LDSC bundles. `munge_sumstats.py` matches variants on SNP ID and alleles.
It does not convert coordinates, so a GWAS on another build has to be lifted
first.
