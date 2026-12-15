#!/usr/bin/env Rscript
###############################################################################
## install_dep2.R - DEP2 is not on Bioconductor or conda, install it from
## GitHub at a pinned commit into the active environment. Idempotent: does
## nothing if that DEP2 is already installed (e.g. in the container image).
## Needs outbound network access on the first run only.
##
##   install_dep2.R [--ref <commit>]
###############################################################################
args <- commandArgs(trailingOnly = TRUE)
ref <- if (length(args) >= 2 && args[1] == "--ref") args[2] else "82cf4ea46c0505081c0b258d5012d33134aeddb1"
lib <- .libPaths()[1]
message("library: ", lib, ", DEP2 ref: ", ref)

installed_ref <- function() {
    if (!requireNamespace("DEP2", quietly = TRUE)) return(NA_character_)
    d <- utils::packageDescription("DEP2")
    d$RemoteSha %||% d$GithubSHA1 %||% "unknown"
}
`%||%` <- function(a, b) if (is.null(a)) b else a

have <- installed_ref()
if (!is.na(have) && (identical(have, ref) || identical(have, "unknown"))) {
    message("DEP2 ", as.character(utils::packageVersion("DEP2")), " (", have, ") already installed, nothing to do")
    quit(save = "no", status = 0)
}
## envs/dep2_DAP.yaml provides every package DEP2 depends on or imports, so
## only DEP2 itself is fetched; anything missing would be installed by remotes
## from CRAN/Bioconductor without upgrading what conda installed.
repos <- c(CRAN = "https://cloud.r-project.org")
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", repos = repos)
options(repos = repos)
remotes::install_github(paste0("mildpiggy/DEP2@", ref), upgrade = "never", build_vignettes = FALSE,
                        dependencies = NA)
stopifnot(requireNamespace("DEP2", quietly = TRUE))
message("DEP2 ", as.character(utils::packageVersion("DEP2")), " installed from ", ref)
