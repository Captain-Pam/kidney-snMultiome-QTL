# SuSiE fine-mapping

Statistical fine-mapping of GWAS, single-cell eQTL and caQTL summary statistics
with [SuSiE-RSS](https://stephenslab.github.io/susieR/) (`runsusie`).
Fine-mapping is run **independently** on each dataset; the fitted objects are
consumed later by `../coloc/coloc_susie` for colocalization.

The sections below cover the GWAS and eQTL branches, which share this
directory's LD panel. The caQTL branch builds LD from reference genotypes
instead of from precomputed blocks, so it is configured separately and
documented in `caqtl_finemapping/README.md`.

## Reference LD panel

The panel is a parameter, not a fixed choice, and it is named in exactly one
place: `process_LD.R`, which indexes the panel's LD blocks into `LD_gr.rds`.
Everything downstream reads that index. Set the directory in the repository
config (see `config.example.sh` at the root), or pass it on the command line:

```sh
export LD_PANEL_DIR=data/reference/ld/1000g_eur_grch38
Rscript process_LD.R                      # or: Rscript process_LD.R <panel_dir>
```

The analyses were run with the **1000 Genomes European panel in GRCh38**.

**The panel and the summary statistics must be in the same genome build.** No
coordinates are converted anywhere in this pipeline: harmonizing the inputs to
one build is a data-preparation step (`gwas_finemapping/process_egfr.R` for the
GWAS), not something the analysis scripts do.

## Layout

```
ld_reference/      LD block index and LD matrix queries
gwas_finemapping/  Fine-map the eGFR GWAS (per independent locus)
eqtl_finemapping/  Fine-map the sc-eQTLs (per cell type / gene)
caqtl_finemapping/ Fine-map the caQTLs (per cell type / caPeak)
```

## Paths

| Placeholder | Contents |
|-------------|----------|
| `data/eqtl/tensorqtl/all_parquets/<ct>.parquet` | tensorQTL eQTL sumstats per cell type (hg38) |
| `data/eqtl/expression_bed/<ct>.expression.bed.gz` | expression matrices (for `sdY`, `N`) |
| `data/gwas/eGFR_sumstats.harmonized.txt.gz` | harmonized eGFR meta-analysis sumstats, in the panel's build |
| `data/gwas/eGFR_loci.rds` | independent GWAS lead SNPs |
| `${LD_PANEL_DIR}/` | LD blocks of the chosen panel (`chr_start_end.gz` + `.npz`) |
| `../ld_reference/LD_gr.rds`, `query_LD.py` | produced/kept in `ld_reference/` |

## `ld_reference/`

| File | Inputs | Outputs |
|------|--------|---------|
| `process_LD.R` | `LD_PANEL_DIR` or `<panel_dir>` argument: LD block files `chr_start_end.gz` + `.npz` | `LD_gr.rds` — a `GRanges` index of every LD block region (with paths to its `.gz`/`.npz`), used to pick the block covering a locus |
| `query_LD.py` | `--ld_prefix` (an LD block), `--input_file` (SNP table with `panel_id1`/`panel_id2` columns), `--output_file`, `--id-cols` | Dense LD (correlation) matrix CSV, subset to the query SNPs, `chr:pos:A1:A2` row/col IDs, multi-allelic sites dropped |

## `gwas_finemapping/` (eGFR GWAS)

| File | Inputs | Outputs |
|------|--------|---------|
| `process_egfr.R` | Harmonized eGFR meta-analysis sumstats; independent lead-SNP list (`eGFR_loci.rds`) | `egfr_gr.rds` (1 Mb window `GRanges` per lead locus), `loci_gr.rds`, `egfr_list_1m.rds` (per-locus sumstats, both allele orientations `vid`/`vid2`) |
| `run_susie.R` | `<locus>` arg; `egfr_list_1m.rds`, `egfr_gr.rds`, `LD_gr.rds`; calls `query_LD.py` | Per locus: `rss.rds` (fitted SuSiE), `res_susie.csv` (per-SNP PIP = `variable_prob`, credible set = `cs`), `meta.csv` (QC), `susie.pdf` |
| `make_submission.R` | `egfr_list_1m.rds` | One Slurm job per locus (`outputs/<locus>/submission.sh`), submits them, then aggregates all `meta.csv` → `susie_meta.csv` |

The GWAS summary statistics must be supplied in the panel's build;
`process_egfr.R` prepares them.

## `eqtl_finemapping/` (sc-eQTL)

| File | Inputs | Outputs |
|------|--------|---------|
| `run_susie.R` | `<cell_type>` arg; tensorQTL parquet (`egene_qval < 0.1`); expression BED (for `sdY`, `N`); `../ld_reference/LD_gr.rds`; calls `query_LD.py` | Per gene: `<ct>/<gene>/rss.rds`, `res_susie.csv`, `susie.pdf`; per cell type `susie_<ct>.csv` (QC table over all genes) |
| `gene_windows_panel.R` | The `res_susie.csv` files above | `gene_gr_panel.rds` — span (`GRanges`) of each fine-mapped gene, used for GWAS↔gene overlap in coloc |

## Per-locus pipeline (both GWAS and eQTL)

1. Pick the LD block covering the most SNPs; query the LD matrix (`query_LD.py`).
2. **Harmonize effect alleles** to the LD panel (flip `BETA`/`slope` when the
   alternate orientation matches).
3. Detect and drop **outlier SNPs** via `kriging_rss`
   (|`z_std_diff`| > `SUSIE_OUTLIER_Z`, default 5), see susieR issue #182.
4. QC: `estimate_s_rss` (`lambda`, sumstat–LD consistency) and `check_alignment`.
5. `runsusie(..., max_iter = SUSIE_MAX_ITER)`, default 500; save the fitted
   object and the per-SNP table.

## Key `meta.csv` / `susie_<ct>.csv` columns

`total_snps`, `outlier_snps`, `finemap_snps`, `lambda`, `alignment`, `error`
(0/1, whether the gene or locus was dropped without a fit), `niter`
(iterations the fit needed) and `cs` (number of credible sets).

## Convergence

Convergence is required, and the requirement is enforced at the point of
fitting rather than by filtering afterwards. `runsusie` is called with
`repeat_until_convergence = FALSE`: `coloc::runsusie` then raises an error when
the IBSS algorithm has not converged within `max_iter` (`SUSIE_MAX_ITER`,
default 500), rather than returning the unconverged fit. The scripts catch that
error, log its message, write nothing for that gene or locus and set
`error = 1`.

A fit is therefore saved only if it converged, and `coloc_susie/run_coloc.R`
reads only saved fits. Non-convergence shows up as `error = 1` with
`susie_rss() did not converge in <max_iter> iterations` in the job log.
