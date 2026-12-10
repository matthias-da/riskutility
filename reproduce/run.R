# SPDX-FileCopyrightText: 2026 Matthias Templ and riskutility contributors
# SPDX-License-Identifier: GPL-3.0-only

# One command rebuilds the health-twin demo with pinned dependencies.
#
# Usage, from the repository root:
#
#     Rscript reproduce/run.R
#
# Steps: (1) activate the project-local renv library in reproduce/ (renv
# bootstraps the pinned renv version itself), (2) restore the package
# versions pinned in reproduce/renv.lock from a dated CRAN snapshot (Posit
# Public Package Manager, 2026-11-10), (3) build and install
# riskutility from this checkout into that library, (4) run
# health_twin_demo.R, which prints the per-person ledger and writes
# reproduce/output/ledger.csv. Needs R >= 4.1 and internet access to the snapshot;
# no paid licence. The lockfile was written with R 4.5.2.

args <- commandArgs(trailingOnly = FALSE)
script <- sub("^--file=", "", args[grep("^--file=", args)])
if (length(script) != 1L) {
  stop("Run this file with Rscript: Rscript reproduce/run.R")
}
repro_dir <- normalizePath(dirname(script))
repo_dir <- dirname(repro_dir)
setwd(repro_dir)
# Dated CRAN snapshot: the pinned versions stay installable as binaries after
# CRAN has moved on to newer versions.
options(repos = c(CRAN = "https://packagemanager.posit.co/cran/2026-11-10"))

t0 <- Sys.time()

# (1) + (2) project-local library with pinned versions
source("renv/activate.R")
renv::restore(prompt = FALSE)

# (3) riskutility from this checkout (R CMD build honours .Rbuildignore)
build_dir <- tempfile("riskutility-build-")
dir.create(build_dir)
status <- system2(file.path(R.home("bin"), "R"),
                  c("CMD", "build", "--no-build-vignettes", "--no-manual",
                    shQuote(repo_dir)),
                  stdout = file.path(build_dir, "build.log"),
                  stderr = file.path(build_dir, "build.log"),
                  env = paste0("TMPDIR=", shQuote(build_dir)))
tarball <- list.files(".", "^riskutility_.*\\.tar\\.gz$", full.names = TRUE)
if (status != 0L || length(tarball) != 1L) {
  stop("R CMD build failed; see ", file.path(build_dir, "build.log"))
}
tarball <- normalizePath(tarball)
invisible(file.rename(tarball, file.path(build_dir, basename(tarball))))
utils::install.packages(file.path(build_dir, basename(tarball)),
                        repos = NULL, type = "source",
                        lib = renv::paths$library(), quiet = TRUE)
cat("Installed riskutility", format(packageVersion("riskutility")),
    "from", repo_dir, "\n\n")

# (4) the demo
source("health_twin_demo.R", echo = FALSE)

cat("\nTotal run time:",
    format(round(difftime(Sys.time(), t0, units = "secs"), 1)), "\n")
