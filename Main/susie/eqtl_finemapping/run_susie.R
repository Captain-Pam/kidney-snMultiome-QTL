library(coloc)
library(data.table)
library(arrow)
library(ggplot2)
library(gridExtra)
library(GenomicRanges)
library(susieR)


var2pos <- function(var_id) {
    pos <- as.numeric(sapply(strsplit(var_id, ':'), function(x) {x[2]}))
    return(pos)
}

cts <- gsub('.parquet', '', list.files('data/eqtl/tensorqtl/all_parquets'))

####################################
# take cell type as input argument #
####################################
args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 0) {
  stop("No input provided. Usage: Rscript script.R <x>")
}
ct <- args[1]
dir.create(ct)

eqtl <- read_parquet(sprintf('data/eqtl/tensorqtl/all_parquets/%s.parquet', ct))
eqtl <- as.data.table(eqtl)
eqtl <- eqtl[eqtl$egene_qval<0.1]

# The LD block index is built by ld_reference/process_LD.R, which takes the
# panel directory as a parameter. The eQTL summary statistics and the LD panel
# must be in the same genome build; these scripts do not convert coordinates.
LD_gr <- readRDS('../ld_reference/LD_gr.rds') # from ld_reference/process_LD.R

query_ld_script <- '../ld_reference/query_LD.py'
outlier_thres <- as.numeric(Sys.getenv('SUSIE_OUTLIER_Z', '5'))  # |z_std_diff| cutoff
max_iter <- as.numeric(Sys.getenv('SUSIE_MAX_ITER', '500'))

Y <- data.frame(fread(sprintf('data/eqtl/expression_bed/%s.expression.bed.gz', ct)))
rownames(Y) <- Y$gene_id
Y <- Y[, 5:ncol(Y)]
Y_sd <- apply(Y, 1, sd)
N <- ncol(Y)

# SuSiE convergence is required, and the requirement is enforced where the fit
# is made: runsusie() is called with repeat_until_convergence = FALSE, which
# makes it raise an error when the IBSS algorithm has not converged within
# max_iter. That error is caught below and the gene is dropped, so every fit
# written to disk has converged. `error` records which genes were dropped and
# `niter` the iterations the surviving fits needed.
susie_meta <- matrix(NA, nrow=length(unique(eqtl$phenotype_id)), ncol=8,
                     dimnames=list(sort(unique(eqtl$phenotype_id)),
                                   c('total_snps','outlier_snps','finemap_snps','lambda',
                                     'alignment','error','niter','cs')))

for (pheno_id in rownames(susie_meta)) {
        
    outdir <- paste0(ct, '/', pheno_id, '/')
    dir.create(outdir)
        
    tmp_eqtl <- eqtl[eqtl$phenotype_id == pheno_id]
    tmp_eqtl <- tmp_eqtl[!duplicated(tmp_eqtl$start_distance)] # exclude multi-allelic sites
    setkey(tmp_eqtl, variant_id)

    tmp_chr <- gsub(':.*', '', tmp_eqtl$variant_id)
    tmp_pos <- var2pos(tmp_eqtl$variant_id)
    gr_panel <- GRanges(seqnames=tmp_chr,
                        ranges=IRanges(tmp_pos, tmp_pos))
    gr_panel$id_qtl <- tmp_eqtl$variant_id

    tmp_eqtl <- tmp_eqtl[gr_panel$id_qtl]
    mcols(gr_panel) <- tmp_eqtl
    gr_panel$panel_id1 <- paste(seqnames(gr_panel), start(gr_panel), gr_panel$A1, gr_panel$A2, sep=':')
    gr_panel$panel_id2 <- paste(seqnames(gr_panel), start(gr_panel), gr_panel$A2, gr_panel$A1, sep=':')

    if (length(gr_panel)<50) {
        system(paste0('rm -r ', outdir))
        susie_meta[pheno_id, 'total_snps'] <- 0
        next
    }
    
    snp_file <- paste0(ct, '/tmp_snps.csv')
    fwrite(data.frame(mcols(gr_panel)), snp_file)

    # pick which LD file region cover most SNPs
    ovlp_snps <- table(subjectHits(findOverlaps(gr_panel, LD_gr)))
    LD_id <- as.numeric(names(ovlp_snps)[which.max(ovlp_snps)])
    ld_prefix <- gsub('.gz', '', LD_gr[LD_id]$LD_gz)

    ld_file <- paste0(ct, '/ld_m_tmp.csv')
    cmd <- sprintf('%s --ld_prefix %s --input_file %s --output_file %s', 
                   query_ld_script, ld_prefix, snp_file, ld_file)
    system(cmd)

    ld_m <- tryCatch({
        read.csv(ld_file, row.names=1)
    }, error = function(e) {
        NULL
    })

    if (is.null(ld_m)) {
        system(paste0('rm -r ', outdir))
        susie_meta[pheno_id, 'total_snps'] <- 0
        next
    }
    
    colnames(ld_m) <- rownames(ld_m)

    # harmonize effect allele with ref panel
    eqtl_panel <- data.table(data.frame(mcols(gr_panel)))
    eqtl_panel <- eqtl_panel[eqtl_panel$panel_id1 %in% rownames(ld_m) | eqtl_panel$panel_id2 %in% rownames(ld_m)]
    eqtl_panel$id_harmonized <- eqtl_panel$panel_id1
    toflip <- eqtl_panel$panel_id2 %in% rownames(ld_m)
    eqtl_panel$id_harmonized[toflip] <- eqtl_panel$panel_id2[toflip]
    eqtl_panel$slope[toflip] <- (-eqtl_panel$slope[toflip])
    setkey(eqtl_panel, id_harmonized)        
    eqtl_panel <- eqtl_panel[rownames(ld_m)]        
    susie_meta[pheno_id, 'total_snps'] <- nrow(eqtl_panel)
        
    # remove outlier snps
    # https://github.com/stephenslab/susieR/issues/182
    z <- eqtl_panel$slope / eqtl_panel$slope_se
    condz_in <- kriging_rss(z, data.matrix(ld_m), n=N)
    outlier <- which(abs(condz_in$conditional_dist$z_std_diff)>outlier_thres)
    susie_meta[pheno_id, 'outlier_snps'] <- length(outlier)

    if (length(outlier)>0) {
        eqtl_panel <- eqtl_panel[-outlier]
        ld_m <- ld_m[-outlier, -outlier]            
    }
    susie_meta[pheno_id, 'finemap_snps'] <- nrow(eqtl_panel)

    d1 <- list()
    d1[['beta']] <- eqtl_panel$slope
    d1[['varbeta']] <- eqtl_panel$slope_se**2
    d1[['snp']] <- eqtl_panel$id_harmonized
    d1[['position']] <- var2pos(eqtl_panel$id_harmonized)
    d1[['type']] <- 'quant'
    d1[['sdY']] <- Y_sd[pheno_id]
    d1[['LD']] <- data.matrix(ld_m)
    d1[['N']] <- N
        
    susie_meta[pheno_id, 'lambda'] <- estimate_s_rss(d1[['beta']]/sqrt(d1[['varbeta']]), d1[['LD']], N)
    susie_meta[pheno_id, 'alignment'] <- check_alignment(d1, do_plot=F)

    # repeat_until_convergence = FALSE: runsusie() raises an error instead of
    # returning a fit that reached max_iter without converging. The message is
    # kept and logged so a gene dropped for non-convergence is distinguishable
    # from one dropped for any other reason.
    fitted_rss <- tryCatch(
        runsusie(d1, max_iter=max_iter, repeat_until_convergence=F),
        error = function(e) conditionMessage(e))

    if (is.character(fitted_rss)) {
        message(sprintf('%s: no SuSiE fit, gene excluded (%s)', pheno_id, fitted_rss))
        system(paste0('rm -r ', outdir))
        susie_meta[pheno_id, 'error'] <- 1
        next
    }

    susie_meta[pheno_id, 'error'] <- 0
    susie_meta[pheno_id, 'niter'] <- if (is.null(fitted_rss$niter)) NA else fitted_rss$niter
    eqtl_panel$variable <- 1:nrow(eqtl_panel)
    res_susie <- merge(x=eqtl_panel, y=summary(fitted_rss)$vars, 
                       by="variable", all.x=TRUE)
        
    saveRDS(fitted_rss, paste0(outdir, 'rss.rds'))
    write.csv(res_susie, paste0(outdir, 'res_susie.csv'))
    
    tmp <- res_susie$cs
    n_cs <- length(unique(tmp[tmp!=(-1)]))
    susie_meta[pheno_id, 'cs'] <- n_cs
    
    print(pheno_id)
    print(round(susie_meta[pheno_id, ], 3))
        
    if (n_cs==0) {
        system(paste0('rm -r ', outdir))
        next
    }
    
    # plot
    res_susie$cs <- as.factor(res_susie$cs)
    pdf(paste(outdir, 'susie.pdf'), 10, 4)
    p1 <- ggplot(res_susie, aes(x=start_distance, y=-log10(pval_nominal))) + geom_point(alpha=0.8) +
            geom_hline(yintercept = -log10(res_susie$pval_nominal_threshold[1]), linetype = "dashed", color = "red") +
            geom_point(data=subset(res_susie, res_susie$cs!=-1), aes(color=cs), size=2) + theme_classic()
    p2 <- ggplot(res_susie, aes(x=start_distance, y=variable_prob)) + geom_point() + 
            geom_point(data=subset(res_susie, res_susie$cs!=-1), aes(color=cs), size=2) + theme_classic()
    grid.arrange(p1, p2, nrow=2)
    dev.off()
}

write.csv(susie_meta, sprintf('susie_%s.csv', ct))
