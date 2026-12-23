# Software versions

Versions of every external tool used for the reported analyses, with the
environment file that installs it. Versions come from the manuscript Methods
and from the installed environments the analyses were run in.

Several tools cannot coexist in one environment (Python 2.7 for MESC and LDSC,
conflicting deep-learning stacks for the sequence models), so there is one
environment per stage.

```
conda env create -f envs/<stage>.yml
conda activate <stage>
```

## Molecular QTL mapping and fine-mapping

| Tool | Version | Environment | Stage |
|---|---|---|---|
| tensorQTL | 1.0.10 | `eqtl.yml` | `Main/eqtl/` cis-eQTL mapping |
| PyTorch | 2.9.0 | `eqtl.yml` | tensorQTL GPU backend |
| RASQUAL | commit `5aa553c` (2021-04-24) | `caqtl.yml` | `Main/caqtl/` caQTL mapping |
| GSL | 2.8 | `caqtl.yml` | RASQUAL build dependency |
| WASP | 0.3.4 | `wasp.yml` | reference-bias correction |
| subset-bam | 1.1.0 | `wasp.yml` | per-donor, per-cell-type BAMs |
| susieR | 0.15.56 | `finemap.yml` + `finemap_R_packages.R` | `Main/susie/` fine-mapping |
| coloc | 5.2.3 | `finemap.yml` + `finemap_R_packages.R` | `Main/coloc/` colocalization |
| R | 4.4.2 | `finemap.yml` | fine-mapping and colocalization |
| PLINK | 1.9 | site install | genotype QC |
| Beagle | 5.5 | site install | genotype phasing |

RASQUAL has no release. It is built from source; `caqtl.yml` records the commit
and the build dependencies.

## Single-cell processing

| Tool | Version | Environment | Stage |
|---|---|---|---|
| Cell Ranger ARC | 2.0.2 | site install | `Main/cellranger_arc/` |
| CellBender | 0.3.2 | `cellbender.yml` | `Main/cellbender/` |
| ArchR | 1.0.3 | site install (R) | ATAC QC |
| scDblFinder | 1.21.2 | site install (R) | doublet detection |
| Seurat | 5.1.0 | site install (R) | QC and differential tests |
| SnapATAC2 | 2.9.0.dev0 | `atac.yml` | `Main/peak_calling/` consensus peaks |
| MACS3 | 3.0.3 | `atac.yml` | peak calling through SnapATAC2 |
| MACS2 | 2.2.9.1 | ChromBPNet environment | peaks for model training |
| scvi-tools | 1.2.2.post2 | `integration.yml` | `Main/integration/` MultiVI |
| PyTorch | 2.4.0 | `integration.yml` | MultiVI backend |
| Scanpy | 1.10.4 | `integration.yml` | integration |
| Scanpy | 1.11.1 | `atac.yml` | peak calling |

SnapATAC2 2.9.0.dev0 is a development build; the Methods cite it as v2.9.

## Genotypes and demultiplexing

| Tool | Version | Environment | Stage |
|---|---|---|---|
| GATK via NVIDIA Clara Parabricks | 4.6.0 | site install | variant calling |
| FastQC | 0.12.1 | site install | read QC |
| Trimmomatic | 0.39 | site install | adapter trimming |
| souporcell | 2.0 | container, see `demux.yml` | `Main/demultiplex/` |
| vireo | 0.5.8 | pip `vireoSNP==0.5.8`, see `demux.yml` | `Main/demultiplex/` |
| demuxlet (popscle) | built from source, see `demux.yml` | | `Main/demultiplex/` |

## Downstream genetics

| Tool | Version | Environment | Stage |
|---|---|---|---|
| pyfocus | 0.802 | `focus.yml` | `Main/sctwas/` TWAS fine-mapping |
| SMR | site install | — | `Main/smr/` SMR and HEIDI |
| Open4Gene | 1.1.0 | site install (R) | `Main/peak_gene_linkage/` |
| MESC | upstream repository, Python 2.7 | `mesc.yml` | `Main/mesc/` mediated heritability |
| LDSC | upstream repository, Python 2.7 | `ldsc.yml` | `Main/sldsc/` S-LDSC, `Main/common/` GWAS munging |

MESC and LDSC were run from their upstream repositories
(https://github.com/douglasyao/mesc and https://github.com/bulik/ldsc) rather
than from a packaged release. MESC has none, and LDSC's only release dates from
2015 and predates the code used here. The environment files pin the Python 2.7
stacks they need.

The S-LDSC wrapper scripts are in `Main/sldsc/`, with coordinate conversion
and GWAS munging in `Main/common/`. The MESC wrapper scripts are in
`Main/mesc/`. MESC also calls PLINK 1.9 and the `gcta_nr_robust` binary it
ships, neither of which `mesc.yml` installs, and `Main/mesc/` uses R 4.4 and a
Python 3 interpreter with the GTEx `qtl` package for its input preparation.

## Sequence-to-function models

`Main/s2f_models/` has its own environments, because ChromBPNet (TensorFlow)
and Cerberus/baskerville (PyTorch) cannot share one. See
`Main/s2f_models/README.md` and `Main/s2f_models/config.example.sh`.

## Reference data

| Resource | Version |
|---|---|
| Genome | GRCh38, `refdata-cellranger-arc-GRCh38-2024-A` |
| Gene annotation | GENCODE v46 (QTL mapping), v48 (sequence models) |
| LD reference | 1000 Genomes Phase 3 European, GRCh38; set by `LD_PANEL_DIR` |
| S-LDSC baseline | baseline v1.2 and baselineLD v2.2 |
| MESC baseline | baselineLD v2.0, pruned, as distributed with MESC |
| dbSNP | build 155 |
