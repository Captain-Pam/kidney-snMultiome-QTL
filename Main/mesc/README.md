# Mediated heritability (MESC)

MESC (Mediated Expression Score Regression, <https://github.com/douglasyao/mesc>)
estimates how much of a trait's heritability acts through cis genetic effects on
gene expression. It works in two stages. First it fits the cis genetic component
of each feature and summarises it as an expression score per SNP. Then it
regresses GWAS chi-square statistics on those scores alongside a baseline
annotation, and reports the heritability attributed to them.

This directory runs that method on the study's own data, through the
individual-level route (`--compute-expscore-indiv`), so the cis component is
fitted from the genotypes and phenotype matrix directly rather than from QTL
summary statistics. It is run twice over the same 12 kidney cell types, once with
gene expression as the feature and once with chromatin accessibility, and
evaluated both per cell type and over the 12 cell types jointly.

MESC's own code is not copied into this repository. Clone it separately and
point `config.sh` at that checkout, which is where these scripts find
`run_mesc.py`, `meta_analyze_weights.py`, the `gcta_nr_robust` binary and the
reference files under `data/`. The results were produced with commit `33b8194`.

## Configuration

Edit `config.sh` and set these to your own, or export them in your submission
script. Every path in the workflow is built from them.

| | |
| --- | --- |
| `MESC_EQTL_DIR`, `MESC_CAQTL_DIR` | Per-modality inputs and results. Each holds the QTL pipeline's own outputs this workflow reads (expression or peak BEDs, covariates, PEER factors) and a `13_mesc/` directory it writes into. |
| `MESC_DIR` | The MESC checkout. |
| `PLINK_BIN` | PLINK 1.9. |
| `MESC_PYTHON`, `MESC_PYTHON3`, `MESC_RSCRIPT` | Interpreters. MESC needs Python 2.7. The peak preparation needs Python 3 with `pandas`, `numpy` and `qtl`. The R scripts need `data.table` and `argparser`. |
| `MESC_PANEL_DIR` | Reference panels by build and population, read as `${MESC_PANEL_DIR}/hg38/EUR_ref_rsid/chrN`. |
| `MESC_DBSNP_DIR` | dbSNP tables used to rename variants to rsIDs. |
| `MESC_LDSC_DIR` | Munged GWAS summary statistics, read under `sumstats/`. |
| `MESC_GENOTYPE_DIR` | Study genotypes, PLINK binary. |
| `MESC_TMP_DIR` | Scratch. MESC writes per-feature genotype subsets here, so give it local scratch with room to spare, outside any shared or version-controlled directory. |

Shell scripts source `config.sh`. The R and Python scripts read the same names
from the environment and stop with a message if one is unset. `MESC_CODE_DIR`
defaults to the directory holding `config.sh`, so the scripts find each other
without configuration.

Two further files under `<modality>/3_mesc_indiv/0_config/` select what is run:
`celltypes.txt`, one cell type per line in the order the array jobs index them,
and `traits.tsv`, one GWAS per line with `trait_order`, `trait_label` and
`gwas_sumstat`, the last being a path relative to `MESC_LDSC_DIR`. The
`traits.tsv` here is an example; replace its rows with your own.

## Workflow

`eqtl/` and `caqtl/` are the same workflow on the two modalities and differ only
in step 1. Run the steps in order. Each has a `run_*.sh` beside it, the `sbatch`
wrapper that submits it, including the array geometry (`--array=1-264%22` is
12 cell types x 22 autosomes for the expression scores).

| Step | What it does |
| --- | --- |
| `1_prepare_inputs` | Builds the phenotype matrix (`GENE`, `CHR`, `TSS`, then one column per donor) and the covariate table, splits the study genotypes by chromosome and renames them to rsIDs, and prepares the 1000 Genomes EUR reference panels. |
| `2_per_celltype_mesc` | `run_mesc.py --compute-expscore-indiv` per cell type and chromosome, then `--h2med` against each GWAS, then a per-cell-type summary. |
| `3_joint_mesc` | `meta_analyze_weights.py` merges the 12 cell types into one annotation, rebinned by cis heritability across all of them, then `--h2med` on the merged annotation. An R check confirms the merged output keeps the per-cell-type SNP rows and the shared `Cis_herit_bin_1..K` columns. |
| `4_h2med_ldsc_munged` | The same `--h2med` step driven from a manifest built over `traits.tsv`, and the collected summaries. |
| `4_summaries` (caQTL) | Assembles the final summary tables across cell types and traits. |

The `run_*.sh` wrappers are submitted from `<modality>/` and write their Slurm
logs to a path relative to it. Slurm will not create that path, so make it first:

```bash
mkdir -p <modality>/3_mesc_indiv/logs/{1_prepare_inputs,2_per_celltype_mesc,3_joint_mesc,4_h2med_ldsc_munged}
```

## Layout

```
config.sh                                    all paths, set these first
<modality>/0_shared/mesc_prepare_utils.R     shared formatting helpers
<modality>/3_mesc_indiv/0_config/            celltypes.txt and traits.tsv
<modality>/3_mesc_indiv/1_prepare_inputs/
<modality>/3_mesc_indiv/2_per_celltype_mesc/
<modality>/3_mesc_indiv/3_joint_mesc/
<modality>/3_mesc_indiv/4_h2med_ldsc_munged/
caqtl/3_mesc_indiv/4_summaries/
```

The `# Example:` block at the top of each file is the command used to run it.

## Parameters and conventions

- `--columns 1,2,3,4` is the `GENE` / `CHR` / `TSS` / first-donor layout of the
  phenotype matrix. MESC takes the cis window as that position +/- 500 kb.
- The position column is the feature anchor, in one-based coordinates. For genes
  it is the TSS, `start + 1` of the expression BED used for QTL mapping
  (`format_expression_bed_for_mesc_indiv`). For peaks it is the midpoint of the
  interval named in the peak ID, `floor((start + 1 + end) / 2)`
  (`format_caqtl_peak_bed_for_mesc_indiv`, via `parse_caqtl_peak_name`).
- Both modalities use the same GTEx feature-filtering thresholds: a feature is
  kept when at least 20% of donors have a raw count >= 6 and at least 20% are
  above an abundance cutoff of 0.1. What is kept is then TMM-normalized and
  inverse-normal transformed. The two differ only in where this is applied and in
  which abundance measure it uses.
- For expression it was applied upstream, by the GTEx pipeline's own
  `eqtl_prepare_expression.py` with `--tpm_threshold 0.1 --count_threshold 6
  --sample_frac_threshold 0.2 --normalization_method tmm`. The matrix here is
  that BED reformatted, and the only rows dropped are the non-autosomal ones,
  because MESC runs per autosome.
- For peaks it is applied in
  `caqtl/3_mesc_indiv/1_prepare_inputs/1_0_prepare_mesc_peak_bed.py`, through
  `qtl.norm`, with CPM in place of TPM because peaks have no transcript length.
- Covariates are the QTL pipeline's own covariate table merged with its PEER
  factors, reshaped to one row per donor, intersected with the genotype `.fam`,
  and reordered to match the phenotype matrix column order, which is what GCTA
  requires.
- `--ref-ld-chr`, `--w-ld-chr` and `--frqfile-chr` point at the baselineLD scores,
  regression weights and allele frequencies that ship with MESC under its
  `data/` directory.
- Expression scores are fitted from the in-sample genotypes; the LD-weighted sum
  over 1 Mb blocks is computed on the 1000 Genomes EUR panel (`--geno-bfile`).
- Both genotype sets are renamed to rsIDs so they match the HapMap3 keep list
  MESC uses by default.
- GCTA REML for cis heritability and PLINK LASSO for the per-SNP weights are run
  by MESC itself, through `--gcta-path` and `--plink-path`.
