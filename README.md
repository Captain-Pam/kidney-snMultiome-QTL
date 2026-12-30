# Kidney single-nucleus multiome project

Most kidney disease-associated genetic variants lie in non-coding regions, yet
linking them to regulatory elements, effector genes and relevant cell types
remains challenging. We integrated paired single-nucleus gene expression and
chromatin accessibility profiles from 191 human kidney samples with
whole-genome sequencing data from 94 donors. This study establishes a multiomic
resource spanning 12 kidney cell types and states. Cell-type-resolved molecular
QTL mapping identified regulatory variants associated with chromatin
accessibility (caQTLs) and gene expression (eQTLs). These results provide a
foundation for translating complex genetic associations into testable,
cell-type-specific mechanistic hypotheses for kidney disease.

![Study overview of the kidney single-nucleus multiome project](Figures/Figure1_Study%20overview.png)

This repository provides analysis code supporting data processing, quality
control and cell-type-resolved molecular QTL mapping. It also includes workflows
for statistical fine-mapping, characterization of molecular QTL genetic
architecture, sequence-to-function models, GWAS–molecular QTL colocalization,
CASCADE classification and gene prioritization.

## Analysis code

Processing and annotation:

- [`cellranger_arc`](Main/cellranger_arc): alignment and quantification of paired Gene Expression and Chromatin Accessibility reads.
- [`cellbender`](Main/cellbender): GEX matrix preparation and CellBender background removal.
- [`demultiplex`](Main/demultiplex): donor assignment for pooled libraries, by consensus across five RNA- and ATAC-based methods.
- [`integration`](Main/integration): joint RNA + ATAC integration and cell-type annotation (scVI, PeakVI, MultiVI).
- [`peak_calling`](Main/peak_calling): per-cell-type peak calling and the consensus peak set.

Molecular QTL mapping:

- [`eqtl`](Main/eqtl): cell-type-resolved cis-eQTL mapping with tensorQTL.
- [`caqtl`](Main/caqtl): cell-type-resolved caQTL mapping with RASQUAL, including allele-specific input preparation.
- [`susie`](Main/susie): GWAS and molecular QTL statistical fine-mapping.

Downstream analyses:

- [`coloc`](Main/coloc): GWAS-molecular QTL colocalization.
- [`peak_gene_linkage`](Main/peak_gene_linkage): single-nucleus peak-to-gene links (Open4Gene).
- [`sctwas`](Main/sctwas): cell-type-resolved TWAS and FOCUS fine-mapping.
- [`smr`](Main/smr): SMR and HEIDI tests.
- [`sldsc`](Main/sldsc): stratified LD score regression of kidney-function GWAS in cell-type-resolved chromatin annotations.
- [`mesc`](Main/mesc): mediated heritability, from cell-type-resolved expression, chromatin and combined expression scores.
- [`s2f_models`](Main/s2f_models): sequence-to-function models (ChromBPNet and a fine-tuned Cerberus) — training, variant effect scoring, attribution and figures.

## Software environments

[`envs/`](envs) holds one environment file per stage, and
[`envs/VERSIONS.md`](envs/VERSIONS.md) lists the version of every external tool
with the stage that uses it. Several tools cannot share one environment, so
each stage has its own:

```sh
conda env create -f envs/eqtl.yml
conda activate eqtl
```

`Main/s2f_models/` has its own environments, described in its README.

## Configuration

Scripts take their paths, scheduler settings and analysis thresholds from the
environment, with defaults that work without any configuration. To change these
in one place, copy the template and edit it:

```sh
cp config.example.sh config.sh
```

This sets the Slurm partitions and account, the job-array limit, the LD
reference directory, and thresholds such as the MAF cutoff and the
colocalization posterior. Shell scripts under `Main/` locate and source
`config.sh` automatically, with three exceptions: `Main/mesc/` and
`Main/s2f_models/` are configured from their own files beside the scripts, and
`Main/susie/caqtl_finemapping/` reads its settings from the environment, so
export them or source `config.sh` before running it. The
R and Python stages mostly take their settings as command-line arguments
instead, with defaults written into the script rather than read from the
environment, including every input and output directory. Those path defaults
are all relative, so nothing points outside the directory the command is run
from.

Scripts that submit Slurm job arrays print the commands to use, splitting the
array when the task table is longer than the scheduler's `MaxArraySize`:

```sh
bash run/1_make_tasks.sh
```

## Data availability

The principal summary-level results from this study will be made publicly
available upon publication. These resources will include single-nucleus eQTL
and caQTL results, molecular QTL fine-mapping results, GWAS–molecular QTL
colocalization results, sequence-to-function model outputs and
gene-prioritization results for five major kidney-function GWAS loci.

Key results can be explored through the [interactive Kidney single-nucleus
multiome portal](https://35.226.63.193.sslip.io/Kidney_snMultiome/). This
temporary URL will be replaced with a permanent domain upon publication.

## Citation

Until the associated manuscript becomes publicly available, please cite this
repository using its URL and the specific commit or release used. Once
available, the manuscript should be cited as the primary reference.

## Contact

For enquiries about this study, please contact the corresponding authors:
Katalin Susztak (ksusztak@pennmedicine.upenn.edu) and David Kelley
(drk@calicolabs.com).
