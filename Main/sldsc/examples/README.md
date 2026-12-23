# One annotation, start to finish

Two wrappers that run the S-LDSC workflow once for a single annotation, so the
pipeline can be exercised without assembling a job manifest. They call the same
scripts as the full workflow in `../annotation/` and `../h2/`, with no
simplified copies.

`PTS.caqtl_peaks.hg19.w0.bed.gz` is a real input from this study: the PTS
caPeak set at empirical FDR < 0.1, lifted to hg19, 25,310 intervals. It is a
gzip-compressed three-column BED with no header, giving chromosome, zero-based
start and exclusive end. `w0` means the intervals are used unextended. It is
an interval file, unrelated to the binary PLINK `.bed` genotype files in the
LDSC reference data.

Run all commands from the repository root. The reference data and the
regression SNP lists described in [../README.md](../README.md) must be in place
first, with `LDSC_DIR`, `LDSC_PYTHON`, `LDSC_REF_DIR`, `LDSC_PRINT_SNPS_DIR` and
`BEDTOOLS_DIR` set in `config.sh`. A GWAS in LDSC format is needed too, which
`Main/common/munge_sumstats.sh` produces.

```sh
WORK="$PWD/example_run"

# Custom LD scores from the BED, then merged with baseline v1.2.
BED_FILE=Main/sldsc/examples/PTS.caqtl_peaks.hg19.w0.bed.gz \
CUSTOM_NAME=PTS_caqtl_peaks \
CUSTOM_PREFIX="$WORK/custom/PTS_caqtl_peaks" \
MERGED_PREFIX="$WORK/baseline_v1_2/PTS_caqtl_peaks" \
BASELINE_MODEL=baseline_v1_2 \
bash Main/sldsc/examples/1_build_custom_and_merge.sh

# The regression.
SUMSTATS=data/sldsc/sumstats/eGFR.sumstats.gz \
MERGED_PREFIX="$WORK/baseline_v1_2/PTS_caqtl_peaks" \
OUT_PREFIX="$WORK/results/eGFR/baseline_v1_2/PTS_caqtl_peaks" \
bash Main/sldsc/examples/2_run_sldsc.sh
```

For the heritability-enrichment branch, merge the *same* custom LD scores with
the other baseline and run the same regression. Leaving `BED_FILE` empty skips
the LD score step and reuses what step 1 already built:

```sh
BED_FILE= \
CUSTOM_NAME=PTS_caqtl_peaks \
CUSTOM_PREFIX="$WORK/custom/PTS_caqtl_peaks" \
MERGED_PREFIX="$WORK/baselineLD_v2_2/PTS_caqtl_peaks" \
BASELINE_MODEL=baselineLD_v2_2 \
bash Main/sldsc/examples/1_build_custom_and_merge.sh

SUMSTATS=data/sldsc/sumstats/eGFR.sumstats.gz \
MERGED_PREFIX="$WORK/baselineLD_v2_2/PTS_caqtl_peaks" \
OUT_PREFIX="$WORK/results/eGFR/baselineLD_v2_2/PTS_caqtl_peaks" \
bash Main/sldsc/examples/2_run_sldsc.sh
```

In each `.results` file the custom annotation is the row whose `Category` is
`CUSTOM_NAME` with `L2_0` appended, so `PTS_caqtl_peaksL2_0` for the commands
above. Read `Coefficient` and `Coefficient_z-score` from the baseline v1.2
results, and `Prop._h2`, `Enrichment` and `Enrichment_p` from the baselineLD
v2.2 ones. If there is no P column for the coefficient, the two-sided tau P
value is `2 * pnorm(-abs(z))` in R, on the coefficient z-score.
