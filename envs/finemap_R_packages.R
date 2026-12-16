# R packages for fine-mapping and colocalization that are installed from CRAN
# rather than conda, at the versions used for the reported results.
#
#   conda activate finemap
#   Rscript envs/finemap_R_packages.R
#
# Run after creating the environment from envs/finemap.yml, which provides R
# itself and the Bioconductor packages.

packages <- c(
    susieR = '0.15.56',
    coloc  = '5.2.3'
)

if (!requireNamespace('remotes', quietly = TRUE)) {
    install.packages('remotes', repos = 'https://cloud.r-project.org')
}

for (pkg in names(packages)) {
    want <- packages[[pkg]]
    have <- tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_)
    if (identical(have, want)) {
        message(sprintf('%s %s already installed', pkg, want))
        next
    }
    message(sprintf('installing %s %s (found: %s)', pkg, want, if (is.na(have)) 'none' else have))
    remotes::install_version(pkg, version = want, repos = 'https://cloud.r-project.org',
                             upgrade = 'never')
}

for (pkg in names(packages)) {
    message(sprintf('%s: %s', pkg, utils::packageVersion(pkg)))
}
