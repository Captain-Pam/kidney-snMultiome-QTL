# R packages for fine-mapping and colocalization that are not installed from
# conda, at the versions used for the reported results.
#
#   conda activate finemap
#   Rscript envs/finemap_R_packages.R
#
# Run after creating the environment from envs/finemap.yml, which provides R
# itself and the Bioconductor packages.
#
# coloc comes from CRAN. susieR 0.15.56 was never released to CRAN, so it is
# installed from the upstream commit that carries that version.

cran_packages <- c(coloc = '5.2.3')
github_packages <- c(susieR = 'stephenslab/susieR@dbb69cbb76f0ddfe063f2a6d88535b101fbf1106')
github_versions <- c(susieR = '0.15.56')

if (!requireNamespace('remotes', quietly = TRUE)) {
    install.packages('remotes', repos = 'https://cloud.r-project.org')
}

installed_version <- function(pkg) {
    tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_)
}

for (pkg in names(cran_packages)) {
    want <- cran_packages[[pkg]]
    have <- installed_version(pkg)
    if (identical(have, want)) {
        message(sprintf('%s %s already installed', pkg, want))
        next
    }
    message(sprintf('installing %s %s (found: %s)', pkg, want, if (is.na(have)) 'none' else have))
    remotes::install_version(pkg, version = want, repos = 'https://cloud.r-project.org',
                             upgrade = 'never')
}

for (pkg in names(github_packages)) {
    want <- github_versions[[pkg]]
    have <- installed_version(pkg)
    if (identical(have, want)) {
        message(sprintf('%s %s already installed', pkg, want))
        next
    }
    message(sprintf('installing %s %s (found: %s)', pkg, want, if (is.na(have)) 'none' else have))
    remotes::install_github(github_packages[[pkg]], upgrade = 'never')
}

for (pkg in c(names(cran_packages), names(github_packages))) {
    message(sprintf('%s: %s', pkg, utils::packageVersion(pkg)))
}
