# Index the LD blocks of the chosen reference panel.
#
# Writes LD_gr.rds, a GRanges of every block region with the paths to its .gz
# (variant metadata) and .npz (correlation matrix), used to pick the block
# covering a locus.
#
# This is the only place the LD panel directory is named: downstream scripts
# just read LD_gr.rds. Give it as the first argument or in LD_PANEL_DIR, so no
# panel path or genome build is written into any script. Block files are named
# <chr>_<start>_<end>.gz with a matching .npz. Run from the ld_reference/
# directory.
#
# The panel must be in the same genome build as the summary statistics being
# fine-mapped; no coordinates are converted anywhere in this pipeline.
library(rtracklayer)

args <- commandArgs(trailingOnly = TRUE)
panel_dir <- if (length(args) >= 1) args[1] else Sys.getenv('LD_PANEL_DIR')
if (!nzchar(panel_dir)) {
    stop('no LD panel directory given: pass it as the first argument or set LD_PANEL_DIR')
}
message(sprintf('LD panel directory: %s', panel_dir))

LD_gz <- list.files(panel_dir, pattern = "\\.gz$", full.names = TRUE)
if (length(LD_gz) == 0) {
    stop(sprintf('no LD block files (<chr>_<start>_<end>.gz) found in %s', panel_dir))
}

pos_df <- t(data.frame(strsplit(gsub('.*/|.gz', '', LD_gz), '_')))
LD_gr <- GRanges(seqnames=pos_df[,1],
                 ranges=IRanges(as.numeric(pos_df[,2]), as.numeric(pos_df[,3])))
LD_gr$LD_gz <- LD_gz
LD_gr$LD_npz <- gsub('.gz', '.npz', LD_gz)
LD_gr <- sort(LD_gr)
saveRDS(LD_gr, 'LD_gr.rds')
message(sprintf('indexed %d LD blocks to LD_gr.rds', length(LD_gr)))
