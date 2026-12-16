# GWAS–eQTL colocalization

Colocalization of the **eGFR GWAS** (kidney function, meta-analysis, N ≈ 1.7M)
against **single-cell eQTLs** across kidney cell types, using the
[`coloc`](https://chr1swallace.github.io/coloc/) package. Two complementary
strategies are provided:

```
coloc_abf/    coloc.abf  — single-causal-variant, LD-free, runs on hg38 sumstats
coloc_susie/  coloc.susie — multiple causal variants, uses SuSiE fits from ../susie
```

A pair is called colocalized when **PP.H4 ≥ `COLOC_PPH4`** (default 0.7).

## Settings

Thresholds and the GWAS sample size are read from the environment rather than
written into the scripts, so they can be set once in the repository config (see
`config.example.sh` at the root):

| Variable | Default | Used by |
|---|---|---|
| `GWAS_N` | `1.7e6` | `coloc_abf/run_coloc.R`, as the trait's sample size. coloc derives the trait's phenotype variance from `N` and `MAF`, so this must be the GWAS sample size and not the number of QTL donors |
| `COLOC_PPH4` | `0.7` | both pipelines, for calling and saving a colocalizing pair |
| `GWAS_WINDOW` | `100000` | `coloc_abf`, width of the window centred on each GWAS index variant |
| `MIN_SHARED` | `20` | `coloc_abf`, minimum variants shared between the two datasets |
| `MIN_SHARED_SUSIE` | `50` | `coloc_susie`, the same for the SuSiE fits |
| `REQUIRE_SUSIE_CONVERGED` | `1` | `coloc_susie`, use only SuSiE fits that converged |

## Paths

`coloc_susie` reads the SuSiE fits produced by the sibling
`../../susie` stage via relative paths; raw sumstats are expected under `data/`
(same layout as `../susie/README.md`). The locus plots need a gene model in the
same genome build, `data/reference/gene_model_hg38.rds` by default and
`GENE_MODEL` to point elsewhere.

## `coloc_abf/` (single causal variant)

Works directly on summary statistics in **hg38**; no LD panel required.

| File | Inputs | Outputs |
|------|--------|---------|
| `gene_range.R` | tensorQTL eQTL parquets (hg38, `egene_qval < 0.1`) | `gene_gr.rds` — hg38 gene window `GRanges` per cell type |
| `run_coloc.R` | eQTL parquets; expression BED (`sdY`); eGFR per-locus sumstats (`egfr_list.rds`, `GWAS_WINDOW` windows); independent loci (`gr_indep.rds`); `gene_gr.rds` | `outputs/<ct>.csv` (all gene×locus tests: PP.H0–H4, top SNP, z-scores), `coloc_res/*.rds` when PP.H4 ≥ `COLOC_PPH4`, combined `coloc_<PP.H4>_z.csv` |
| `plot.R` | `coloc_res/*.rds`; eGFR + eQTL sumstats; hg38 gene models | `plots/*.pdf` — eGFR vs sc-eQTL locus plots + gene track (`Gviz`) |

Per gene×locus: match SNPs across datasets handling **both allele orientations**
(`id1`/`id2`, flip eQTL `slope`), require ≥ 20 shared SNPs, then
`coloc.abf()` with both datasets as `quant` (eGFR uses `N`, `MAF`; eQTL uses `sdY`).

## `coloc_susie/` (multiple causal variants)

Consumes the fitted SuSiE objects from `../susie`, in the LD panel's build.

| File | Inputs | Outputs |
|------|--------|---------|
| `run_coloc.R` | GWAS + eQTL SuSiE fits (`rss.rds`) with ≥ 1 credible set and, unless `REQUIRE_SUSIE_CONVERGED=0`, a converged fit; `susie_meta.csv` / `susie_<ct>.csv`; gene/locus `GRanges` for overlap | Per colocalizing pair `outputs/<ct>_<locus>_<gene>/coloc_res.{rds,csv}` (saved when PP.H4 ≥ `COLOC_PPH4`); combined `coloc_all.csv` (every CS-pair test) |
| `filter_coloc.R` | `coloc_all.csv`; the saved `coloc_res.rds`; eQTL + eGFR sumstats | `coloc_<PP.H4>.csv` — colocalizing pairs annotated with **top colocalizing SNP** (max `SNP.PP.H4`), REF/ALT, and directional `eQTL_z` / `eGFR_z` (sign-aligned to a common ALT allele) |
| `plot.R` | `coloc_<PP.H4>.csv`; eGFR + eQTL `res_susie.csv`; gene models in the panel's build | `plots/*.pdf` — 5-panel plots: eGFR −log10P, eGFR PIP, eQTL −log10Q, eQTL PIP, gene track; colored by credible set |

Per pair: match GWAS locus to overlapping genes (`findOverlaps`), intersect SNPs
(require ≥ 50 shared), run `coloc.susie(rss1, rss2)` which tests every credible-set
pair.

## coloc.abf vs coloc.susie

| | `coloc_abf` | `coloc_susie` |
|--|-------------|---------------|
| Causal variants | 1 per locus | multiple (per credible set) |
| LD panel | not needed | the panel indexed by `../susie/ld_reference/process_LD.R` |
| Genome build | hg38 (native) | the panel's build, which the inputs must already match |
| GWAS window | `GWAS_WINDOW`, default 100 kb | 1 Mb |
| Min shared SNPs | `MIN_SHARED`, default 20 | `MIN_SHARED_SUSIE`, default 50 |
| Coloc call | `coloc.abf(d1, d2)` | `coloc.susie(rss1, rss2)` |

Both threshold at **PP.H4 ≥ `COLOC_PPH4`** and report top-SNP directional z-scores so the
effect direction (expression ↔ eGFR) can be interpreted.
