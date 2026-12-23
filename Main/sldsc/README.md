# Stratified LD score regression (S-LDSC)

Partitioned heritability of kidney-function GWAS in cell-type-resolved
chromatin annotations, using LDSC with custom annotations built from this
study's caPeaks and Open4Gene peak-gene links. The analysis asks two questions:
whether SNPs inside a cell type's regulatory regions carry more heritability
than their share of the genome, and which cell types rank highest by the
annotation coefficient.

To run the whole thing once on one annotation, using a real peak set shipped
with this repository, see the [worked example](examples/README.md). The sections
below document the full workflow.

All commands are run from the repository root. Large data and reference files
appear as repository-relative paths under `data/`. Replace them with the paths
used in your environment, or set the tool and reference locations once in
`config.sh` (see `config.example.sh`). The R scripts do not read `config.sh`, so
their paths are always passed as options.

## Two analysis branches

The same custom annotations and the same GWAS are analysed twice. The two
branches differ only in which baseline model the custom LD scores are merged
with, in step 4. The regression command in step 5 is identical.

| Purpose | Baseline model | Statistic read from `.results` |
|---|---|---|
| Prioritize cell types | baseline v1.2 (prefix `baseline`) | annotation coefficient (tau) and its P value |
| Heritability enrichment | baselineLD v2.2 (prefix `baselineLD`) | `Prop._h2`, `Enrichment`, `Enrichment_p` |

This follows the recommendation distributed with the reference files themselves,
in `readme_baseline_versions.txt`: use the baseline model, specifically v1.2,
to identify critical tissues and cell types from the P value of tau, and
baselineLD v2.2 to estimate heritability enrichment of any annotation,
including cell-type-specific ones. The same convention is implemented in
[LDSCforRyten](https://github.com/RHReynolds/LDSCforRyten), which is cited as a
methodological reference and is not a dependency of these scripts.

The two models differ in what the custom annotation is tested against. baseline
v1.2 holds the 53 largely binary functional annotations of Finucane et al. 2015,
with a bug fix: coding regions, conserved elements, promoters, enhancers,
histone marks and their 500 bp flanks. baselineLD v2.2 holds 97, adding ten
minor-allele-frequency bins and continuous annotations that describe
LD-dependent architecture, among them level of LD, predicted allele age,
recombination rate, nucleotide diversity, CpG content, background selection,
conservation scores and molecular-QTL MaxCPP annotations.

That difference cuts both ways, which is why each statistic is read from a
different model. Allele frequency and LD shape how much heritability a SNP
carries, so conditioning on them guards an enrichment estimate against
attributing to an annotation what belongs to the LD and allele-age landscape its
variants sit in. Tau is a different quantity, the per-SNP contribution of the
annotation conditional on every other annotation in the model. Several of the
LD-related annotations are themselves correlated with cell-type-specific
regulatory regions, so conditioning on them can absorb part of the signal a
cell-type annotation is being tested for, which costs sensitivity in the
comparison between cell types.

`--overlap-annot --print-coefficients` is passed in both branches, so each run
returns coefficients *and* enrichment statistics. Which statistic is reported
from which model is a decision about the fit each one is trusted from, not a
limitation of the output.

## Requirements

| Requirement | Set by | Note |
|---|---|---|
| LDSC checkout | `LDSC_DIR` | holds `ldsc.py`, `make_annot.py`, `munge_sumstats.py` |
| Python 2.7 | `LDSC_PYTHON` | the interpreter of `envs/ldsc.yml`, by name on `PATH` or by absolute path |
| bedtools | `BEDTOOLS_DIR` | the directory holding both `bedtools` and `sortBed`, or empty when they are on `PATH` |
| R and packages | - | R 4.4 with `argparser` and `data.table`, reading and writing gzip |
| Reference bundles | `LDSC_REF_DIR` | see below |

`make_annot.py` reaches bedtools through pybedtools, which is why `sortBed` has
to be present under the same name LDSC expects.

## Reference data

LDSC and its reference bundles are not redistributed here. Point `LDSC_REF_DIR`
at a directory holding the files the LDSC authors distribute, in this layout:

| Resource | Files |
|---|---|
| 1000G Phase 3 EUR genotypes | `1000G_Phase3_EUR_plinkfiles/1000G.EUR.QC.<chr>.{bed,bim,fam}` |
| Allele frequencies | `1000G_Phase3_EUR_plinkfiles/1000G.EUR.QC.<chr>.frq` |
| Regression weights | `1000G_Phase3_EUR_weights_hm3_no_MHC/<chr>.l2.ldscore.gz`, `.l2.M_5_50` |
| baseline v1.2 | `1000G_Phase3_EUR_baseline_v1.2_ldscores/baseline.<chr>.{annot.gz,l2.ldscore.gz,l2.M,l2.M_5_50}` |
| baselineLD v2.2 | `1000G_Phase3_EUR_baselineLD_v2.2_ldscores/baselineLD.<chr>.{annot.gz,l2.ldscore.gz,l2.M,l2.M_5_50}` |
| GWAS allele merge list | `w_hm3.snplist` |

These are directory names this repository's scripts expect, not the names of the
archives as downloaded. Extract the bundles under these names or pass the
corresponding path options. All four file types are needed for each baseline:
the merge script reads `.annot.gz`, `.l2.ldscore.gz`, `.l2.M` and `.l2.M_5_50`.

An hg38 baseline bundle is not interchangeable with this hg19 profile.
Genotypes, annotations, frequencies, weights and custom LD scores all have to
come from one internally matched build.

The reported analyses used the Python 2.7 implementation of
[LDSC](https://github.com/bulik/ldsc) from its repository, not the 2015 v1.0.0
release. The Python dependencies are pinned in `envs/ldsc.yml`, with versions
in `envs/VERSIONS.md`.

### Regression SNP lists

`ldsc.py --l2` takes `--print-snps` to restrict the reported LD scores to the
regression SNP set. The annotation itself still covers every reference SNP on
the chromosome, so this option controls which rows are written out, not what is
annotated.

The list used here is **not** the generic `hm.<chr>.snp` file. It is the SNP
column of the baseline LD score files, which guarantees that the custom and
baseline LD scores carry exactly the same regression SNPs in the same order, as
step 4 requires. Build it before step 3, after checking that the two baseline
models agree:

```sh
BASE=data/reference/ldsc/1000G_Phase3_EUR_baseline_v1.2_ldscores/baseline
BASELD=data/reference/ldsc/1000G_Phase3_EUR_baselineLD_v2.2_ldscores/baselineLD
mkdir -p data/reference/ldsc/print_snps

for chr in $(seq 1 22); do
    # The two models must describe the same SNPs, in the same order.
    diff <(zcat "${BASE}.${chr}.l2.ldscore.gz" | cut -f1-3) \
         <(zcat "${BASELD}.${chr}.l2.ldscore.gz" | cut -f1-3) > /dev/null \
        || { echo "chr${chr}: baseline models disagree" >&2; exit 1; }
    zcat "${BASE}.${chr}.l2.ldscore.gz" | awk 'NR > 1 {print $2}' \
        > "data/reference/ldsc/print_snps/baseline_shared.${chr}.snp"
done
```

In the bundles used here the two lists are identical on every autosome, which is
why one custom LD score build serves both branches. If they ever differ, each
branch needs its own custom LD scores, and the scripts stop rather than
intersect silently.

## Genome build

Peak coordinates come out of the caQTL and peak-gene-linkage pipelines in
**hg38/GRCh38**. Steps 1 and 2 write hg38 BED files, keeping chr1-22 together
with chrX and chrY by default. The intervals are then lifted to
**hg19/GRCh37** to match the reference genotypes and both baseline models. LD
score estimation and regression use autosomes 1-22 only, because that is the
span of the reference bundles. `w0` means no flanking sequence was added to the
peaks.

Baseline v1.2 is also distributed in GRCh38, and annotation coordinates have to
match the build of the model they are merged with. The two EUR bundles used
here are both GRCh37. Their `.l2.ldscore.gz` files carry identical `CHR`, `SNP`
and `BP` columns, checked chromosome by chromosome.

Two shared scripts in `Main/common/` prepare inputs for this workflow, because
other analyses need them too:

- `Main/common/liftover_bed.sh` - UCSC `liftOver` with an hg38-to-hg19 chain.
- `Main/common/munge_sumstats.sh` - LDSC's own `munge_sumstats.py`, producing
  the `.sumstats.gz` that step 5 reads.

## Workflow

Steps 1 and 2 are independent of each other. If you already have an hg19 BED
file for an annotation of your own, prepare the reference data and start at
step 3.

### 1. caQTL peak sets (`annotation/1_build_caqtl_peak_sets.R`)

```sh
Rscript Main/sldsc/annotation/1_build_caqtl_peak_sets.R \
    --collect_root data/caqtl/collect_results \
    --out_root data/sldsc/annotations \
    --fdr_cutoff 0.1
```

Reads, for each cell type named by `--celltypes`, two files under
`<collect_root>/full_peer2_none/`:

| File | Contents |
|---|---|
| `rasqual_<celltype>_full_peer2_none_merged.txt` | headerless 25-column RASQUAL output, first column `Feature_ID` |
| `<celltype>_full_caPeaks_FDR0.1.tsv` | the significant caPeaks, a table with a `Feature_ID` column |

Peak identifiers are parsed as `chr-start-end`, with hyphens, not
`chr:start-end`. The FDR is not recomputed here. `--fdr_cutoff` selects which
precomputed caPeak table to read, and the script intersects it with the peaks
that have a converged RASQUAL fit.

### 2. Open4Gene peak sets (`annotation/2_build_o4g_peak_sets.R`)

```sh
Rscript Main/sldsc/annotation/2_build_o4g_peak_sets.R \
    --combine_file data/peak_gene_linkage/combine_peak_gene.txt.gz \
    --qc_dir data/peak_gene_linkage/qc_details \
    --out_dir data/sldsc/annotations/hg38/w0 \
    --fdr_cutoff 0.05
```

| Input | Contents |
|---|---|
| `--combine_file` | peak-gene test results with columns `Peak`, `Celltype`, `zero_FDR`, `count_FDR` |
| `--qc_dir` | one `qc_details_<celltype>.tsv.gz` per cell type, with a peak column and `keep_ct` |

The background set for a cell type is the peaks whose `keep_ct` flag is true. A
peak is linked when it is in that background and has at least one pair with both
FDR values present and either of them below `--fdr_cutoff`.

### The six annotation sets

| Source | Annotation set | Contents |
|---|---|---|
| caQTL | `caqtl_all_peaks` | every peak with a converged RASQUAL fit |
| caQTL | `caqtl_peaks` | significant caPeaks, empirical FDR < 0.1 |
| caQTL | `caqtl_non_peaks` | tested peaks that are not caPeaks |
| Open4Gene | `o4g_all_peaks` | background peaks entering the peak-gene test |
| Open4Gene | `o4g_linked_peaks` | peaks linked to a gene, FDR < 0.05 |
| Open4Gene | `o4g_non_linked_peaks` | tested peaks with no linked gene |

Each analysis keeps the threshold of the upstream test that produced it, and
defines its negative set as the remaining peaks of its own background. The
caPeak empirical FDR of 0.1 is the threshold used throughout this study for
caQTL discovery. The Open4Gene threshold of 0.05 applies to the peak-gene
association FDR, a different test on a different null. Forcing one number on
both would mean reporting peak sets that differ from the ones the rest of the
study is built on.

### Lift the peak sets to hg19

```sh
bash Main/common/liftover_bed.sh \
    --in_dir data/sldsc/annotations/hg38 \
    --out_dir data/sldsc/annotations/hg19 \
    --out_summary data/sldsc/annotations/manifest/liftover_summary.tsv
```

### 3. Custom LD scores (`annotation/3_make_annot_and_ldscores.sh`)

```sh
bash Main/sldsc/annotation/3_make_annot_and_ldscores.sh \
    --bed_file data/sldsc/annotations/hg19/w0/caqtl_peaks/PTS.bed.gz \
    --out_prefix data/sldsc/ldscores/custom/hg19/w0/caqtl_peaks/PTS/PTS
```

`make_annot.py` maps the BED onto the reference SNPs of each chromosome, then
`ldsc.py --l2 --ld-wind-cm 1 --thin-annot` computes annotation-specific LD
scores. `--ld-wind-cm 1` matches the window used by both baseline models.
`--chroms` defaults to 1-22.

Run once per annotation set and cell type. The reported analysis used six
annotation sets across twelve cell types, so 72 runs.

### 4. Merge with a baseline model (`h2/1_merge_ldscores.R`)

```sh
# Cell-type prioritization branch
Rscript Main/sldsc/h2/1_merge_ldscores.R \
    --custom_prefix data/sldsc/ldscores/custom/hg19/w0/caqtl_peaks/PTS/PTS \
    --merged_prefix data/sldsc/ldscores/baseline_v1.2/hg19/w0/caqtl_peaks/PTS/PTS \
    --custom_name PTS \
    --baseline_dir data/reference/ldsc/1000G_Phase3_EUR_baseline_v1.2_ldscores \
    --baseline_prefix baseline

# Heritability enrichment branch, same custom LD scores
Rscript Main/sldsc/h2/1_merge_ldscores.R \
    --custom_prefix data/sldsc/ldscores/custom/hg19/w0/caqtl_peaks/PTS/PTS \
    --merged_prefix data/sldsc/ldscores/baselineLD_v2.2/hg19/w0/caqtl_peaks/PTS/PTS \
    --custom_name PTS \
    --baseline_dir data/reference/ldsc/1000G_Phase3_EUR_baselineLD_v2.2_ldscores \
    --baseline_prefix baselineLD
```

The custom annotation is appended as one extra column, named `<custom_name>L2`
in the LD score files. For the LD score files the script checks that `CHR`,
`SNP` and `BP` are identical between custom and baseline, in the same order, and
stops instead of joining on a subset. For the `.annot.gz` files it checks the
row count and appends by row position, so those files have to follow the same
reference SNP order as well. Step 3 produces that order, and the `--print-snps`
list above is what keeps the LD score files aligned.

### 5. Run the regression (`h2/2_run_sldsc.sh`)

```sh
bash Main/sldsc/h2/2_run_sldsc.sh \
    --sumstats data/sldsc/sumstats/eGFR.sumstats.gz \
    --merged_prefix data/sldsc/ldscores/baseline_v1.2/hg19/w0/caqtl_peaks/PTS/PTS \
    --out_prefix data/sldsc/h2/baseline_v1.2/eGFR/caqtl_peaks/PTS/PTS
```

The wrapper calls LDSC with the arguments below. Angle brackets mark
placeholders, so this block is a description, not a runnable command.

```text
ldsc.py --h2 <sumstats>
    --ref-ld-chr  <merged_prefix>.
    --w-ld-chr    <ref>/1000G_Phase3_EUR_weights_hm3_no_MHC/
    --frqfile-chr <ref>/1000G_Phase3_EUR_plinkfiles/1000G.EUR.QC.
    --overlap-annot --print-coefficients --out <out_prefix>
```

`--overlap-annot` accounts for overlap between annotations when computing
enrichment. `--print-coefficients` adds the coefficient, its standard error and
its z-score to the results table. `ldsc.py` writes `<out_prefix>.results` and
`<out_prefix>.log`.

One run per trait, annotation set and cell type, in each branch. Changing branch
means changing `--merged_prefix` and `--out_prefix` together, or the second
model overwrites the first model's results.

### The job manifest

The collection steps work from a manifest with one row per regression. It is
what ties a `.results` file back to its trait, cell type and annotation:
`3_collect_custom_rows.R` finds the results through `h2_out_prefix`, and
`4_collect_qc_from_logs.R` finds the log through `h2_out_prefix` or `job_id`.
Write one manifest per branch, because `h2_out_prefix` differs between them.

The cluster scripts that generated it in this study scheduled the runs as job
arrays and are not part of this workflow, so build the table however suits your
setup. Required columns:

| Column | Contents |
|---|---|
| `job_id` | unique row identifier |
| `build` | genome build label, `hg19` here |
| `window` | peak extension label, `w0` here |
| `annotation_type` | annotation label, used for grouping and FDR correction |
| `cell_type` | cell type of the annotation |
| `h2_out_prefix` | the `--out_prefix` given in step 5, without `.results` |

`trait_id` is optional and is carried through to the output when present.
`custom_name` is optional and defaults to `cell_type`. `annotation_type` is free
text. This study used the six labels listed above, but any label works.

One row, matching the commands above:

```tsv
job_id	trait_id	build	window	annotation_type	cell_type	custom_name	h2_out_prefix
1	eGFR	hg19	w0	caqtl_peaks	PTS	PTS	data/sldsc/h2/baseline_v1.2/eGFR/caqtl_peaks/PTS/PTS
```

### 6. Collect the custom annotation rows (`h2/3_collect_custom_rows.R`)

```sh
Rscript Main/sldsc/h2/3_collect_custom_rows.R \
    --manifest data/sldsc/h2/baseline_v1.2/manifest/h2_jobs.tsv \
    --out_file data/sldsc/h2/baseline_v1.2/summary/h2_custom_rows.tsv.gz
```

Keeps only the custom annotation row of each `.results` file and adds two
enrichment FDR columns. `Enrichment_fdr_within_file` corrects across all
annotation rows of one LDSC result, `Enrichment_fdr_global` across the custom
rows of every job in the manifest. When LDSC writes no P column, the tau P value
is computed from the coefficient z-score.

### 7. Regression QC (`h2/4_collect_qc_from_logs.R`)

```sh
Rscript Main/sldsc/h2/4_collect_qc_from_logs.R \
    --manifest data/sldsc/h2/baseline_v1.2/manifest/h2_jobs.tsv \
    --out_file data/sldsc/h2/baseline_v1.2/summary/h2_qc_metrics.tsv.gz \
    --summary_md data/sldsc/h2/baseline_v1.2/summary/h2_qc_summary.md
```

Reports h2, intercept, intercept standard error and mean chi-square per job.
With no thresholds given it flags an intercept outside 0.8 to 1.1, an intercept
standard error above 0.1, and a mean chi-square below 1.02, along with missing
results, missing logs and nonpositive heritability estimates. All four bounds
are options.

The log is read from `<h2_out_prefix>.log`, which is where `ldsc.py` writes it.
Pass `--log_dir` only for logs collected elsewhere under a job-id file name.

QC produces flags. It does not filter, and step 8 reads the table from step 6
regardless of what step 7 reports.

### 8. Rank cell types by tau (`h2/5_rank_celltypes_tau_fdr.R`)

```sh
Rscript Main/sldsc/h2/5_rank_celltypes_tau_fdr.R \
    --in_file data/sldsc/h2/baseline_v1.2/summary/h2_custom_rows.tsv.gz \
    --out_file data/sldsc/h2/baseline_v1.2/summary/tau_p_celltype_rank.tsv.gz
```

Orders rows by the tau P value and applies Benjamini-Hochberg correction twice,
within each `annotation_type` and across the whole input table. Neither
calculation groups by trait, so a table holding several GWAS is corrected and
ranked across traits together. For per-trait rankings, pass one input table per
trait.

This step belongs to the baseline v1.2 branch.

## Reading the results

The custom annotation appears in `.results` under a derived name, not under
`--custom_name` itself. The merge appends `L2` to the column, and LDSC appends
`_0` to the category, so `--custom_name PTS` becomes category `PTSL2_0`.

| Branch | Columns |
|---|---|
| baseline v1.2 | `Coefficient`, `Coefficient_std_error`, `Coefficient_z-score` |
| baselineLD v2.2 | `Prop._h2`, `Enrichment`, `Enrichment_p` |

LDSC does not always write a P value for the coefficient. The two-sided tau P
value is `2 * pnorm(-abs(z))` on the coefficient z-score, which is what
`3_collect_custom_rows.R` computes when the column is absent.

## Layout

```text
annotation/   peak sets and custom LD scores
h2/           baseline merge, regression, result collection
examples/     one runnable annotation, start to finish
```

`examples/` carries a real input, `PTS.caqtl_peaks.hg19.w0.bed.gz`, the PTS
caPeak set at FDR < 0.1 (25,310 hg19 intervals, three columns, no header). See
[examples/README.md](examples/README.md).
