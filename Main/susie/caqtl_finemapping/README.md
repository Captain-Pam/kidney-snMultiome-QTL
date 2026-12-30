# caQTL fine-mapping

The caQTLs were mapped with RASQUAL
(<https://github.com/natsuhiko/rasqual>), which tests a peak's accessibility
against genotype using both the between-donor count differences and the
allele-specific reads within heterozygotes. A caQTL peak therefore has many
associated variants in linkage disequilibrium with one another, and the lead
variant need not be the causal one.

Each caPeak is fine-mapped in one cell type with SuSiE-RSS (`coloc::runsusie`),
which gives every variant a posterior inclusion probability and groups them into
credible sets, each set being a set of variants one of which is a signal.

## Reference LD

LD is computed from the **1000 Genomes European panel in GRCh38**, as genotypes
rather than as precomputed blocks: for each case the panel is subset to that
peak's variants with PLINK and the correlation matrix is formed from the
dosages.

Variants are matched to the panel by `chr:pos`, read from the second column of
the panel's `.bim`, so that column has to carry positional IDs and not rsIDs.
The caQTL allele representation is then reconciled with the panel's, accepting
direct, swapped, complemented and complement-swapped matches. PLINK dosage is
forced to the caQTL `A1` representation with `--a1-allele`, so the summary
statistics are used without any further allele flipping.

## Workflow

Run the steps in order. Each has a `run_*.sh` or `submit_*.sh` beside it that
wraps it, with the array geometry for the Slurm steps.

| Step | What it does |
| --- | --- |
| `1_prepare` | Builds the case manifest over cell types and caPeaks, converts each peak's associations to `beta`/`se`, harmonizes alleles to the panel, writes the per-case PLINK input, and splits the cases into chunks. |
| `2_run_susie` | Per case: extracts the panel genotypes, builds the LD matrix, screens the summary statistics against it with `kriging_rss`, and fits `coloc::runsusie`. Writes the fitted object, the credible sets and a per-case summary row. |
| `3_summary` | Collects the per-case rows into the run summary, the status counts and the failed-case table. |
| `4_merge_res` | Merges every per-case `res_susie.csv` into one table across cell types. |

Parameters are flags on the wrappers. The reported results used the defaults:
`--palindromic-policy keep`, `--min-snps 1`, `--chunk-size 100`,
`--min-susie-snps 1`, `--outlier-thres 5` (the `kriging_rss` z-score cutoff
above which a variant is dropped) and `--plot-policy cs_only`.

## Configuration

Paths are flags with relative defaults, so the workflow runs from the
repository root without configuration. Three are also read from the
environment, which is where the repository config sets them:

| | |
| --- | --- |
| `CAQTL_SUSIE_DIR` | Result root, written into, shared by all four steps. Default `data/caqtl_susie_1kgp_hg38`. Step 4 reads it only from the environment, so set it here rather than per step. |
| `KGP_PLINK_PREFIX` | 1000 Genomes EUR GRCh38 PLINK prefix. Default `data/reference/1kgp/hg38_eur`. |
| `PLINK_BIN`, `RSCRIPT_BIN` | PLINK 1.9 and Rscript. |

`SLURM_ACCOUNT` and `SLURM_CPU_PARTITION` are passed to `sbatch` by
`2_4_submit_caqtl_kgp_array.sh` when they are set, because an `#SBATCH`
directive cannot expand a shell variable.

## Expected inputs

| Path | Contents |
|---|---|
| `data/caqtl/<cell_type>_full_caPeaks_FDR0.1.tsv` | RASQUAL full-mode associations for the caPeaks of one cell type, with a header |
| `data/caqtl/caqtl_summary.csv` | `cell_type` and `samples` columns, the donor count used as `N` |
| `data/caqtl/<cell_type>_peaks/counts.mtx.peak501.txt` | Peak count matrix, used only to record a peak-level `sdY` |
| `${KGP_PLINK_PREFIX}.{bed,bim,fam}` | 1000 Genomes EUR GRCh38 reference genotypes |

The association table is read with RASQUAL's own column names: `Feature_ID`,
`rs_ID`, `Chromosome`, `SNP_position`, `Ref_allele`, `Alt_allele`,
`Allele_frequency`, `Chi-square_statistic`, `Effect_size` and
`Convergence_status`, plus `q_val`. `Feature_ID` names the peak as
`<chr>-<start>-<end>`.

## Conventions

- **`slope` is the effect of the alternative allele**, which the
  `effect_allele` column records.
- **Only variants at MAF >= 0.05 are fine-mapped.** No frequency filter is
  applied in this workflow; RASQUAL has already restricted its output to
  `0.05 <= AF <= 0.95`.
- **`N` is the donor count** for the cell type, taken from the caQTL summary.
- **Every case is recorded, including the ones that produce nothing.** A case
  that yields no credible set is written out for PIP inspection, and a case that
  does not reach a fit keeps a row carrying its status. `fail_reason`
  distinguishes the causes of a `susie_failed` case: `not_converged`,
  `prior_variance_too_large`, `single_snp` or `other`. The per-cause counts are
  collected in `4_summary/caqtl_kgp_hg38_fail_reason_counts.tsv`.
- Per-peak PDFs are written only for cases with a credible set, which is the
  `cs_only` plot policy.

The `# Example:` block at the top of each file shows how it is invoked.
