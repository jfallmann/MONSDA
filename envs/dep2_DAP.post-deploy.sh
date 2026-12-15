#!/usr/bin/env bash
# Post-deploy hook for envs/dep2_DAP.yaml. Snakemake runs it automatically
# after creating the conda environment; docker/Dockerfile and
# containers/apptainer/dep2_DAP.def run it while building the image.
#
# DEP2 is neither on Bioconductor nor on conda-forge/bioconda, so it is
# installed from GitHub at the commit MONSDA pins (keep in sync with DEP2_REF
# in MONSDA/extras/DAP.py and scripts/Analysis/DAP/install_dep2.R). All of its
# dependencies come from the conda environment. Needs network access once.
set -euo pipefail

DEP2_REF="${DEP2_REF:-82cf4ea46c0505081c0b258d5012d33134aeddb1}"
PREFIX="${CONDA_PREFIX:?CONDA_PREFIX is not set}"

DEP2_REF="$DEP2_REF" "$PREFIX/bin/Rscript" --no-environ --no-restore --no-save -e '
ref <- Sys.getenv("DEP2_REF")
have <- if (requireNamespace("DEP2", quietly = TRUE)) utils::packageDescription("DEP2")$RemoteSha else NA
if (!is.null(have) && !is.na(have) && identical(have, ref)) {
    message("DEP2 ", ref, " already installed")
} else {
    options(repos = c(CRAN = "https://cloud.r-project.org"))
    remotes::install_github(paste0("mildpiggy/DEP2@", ref), upgrade = "never",
                            build_vignettes = FALSE, dependencies = NA)
}
stopifnot(requireNamespace("DEP2", quietly = TRUE))
message("DEP2 ", as.character(utils::packageVersion("DEP2")), " (", ref, ") ready")
'
