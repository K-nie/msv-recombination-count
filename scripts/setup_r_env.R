#!/usr/bin/env Rscript
# Build the project-local R library the figure scripts run against.
#
#   Rscript scripts/setup_r_env.R
#
# Creates renv/ , .Rprofile and renv.lock, so the figures are built against
# fixed package versions rather than whatever sits in the user library.
#
# Why ggplot2 3.5.x and not 4.x: ggnewscale::new_scale_fill(), which the
# ggtree annotation idiom needs for a second tip-annotation fill scale, fails
# on a ggtree object under ggplot2 4.0.3 with "$ operator is invalid for
# atomic vectors". ggnewscale 0.5.2 is the current CRAN release, so the fix is
# the environment. ggtreeExtra comes with it: its geom_fruit is the
# purpose-built function for several tip-annotation layers and is what the
# figure script uses.
#
# Why the packages go in with utils::install.packages rather than
# renv::install: renv insists on building every dependency from source into
# the project library, and nlme (pulled in by ape) carries Fortran. This
# machine runs an x86_64 R under Rosetta, R's Makeconf looks for
# /opt/gfortran/bin/gfortran, and the only gfortran here is an arm64 Homebrew
# build at the local R or Python installation which cannot produce x86_64 objects.
# Installing the CRAN macOS binaries avoids the compiler altogether; renv
# still owns the lockfile, which is what pins the versions. Installing the
# official x86_64 gfortran (mac.r-project.org) needs an administrator
# password and would let renv::install work directly.

options(repos = c(CRAN = "https://cran.r-project.org"))

if (!requireNamespace("renv", quietly = TRUE)) install.packages("renv")
if (!file.exists("renv.lock") || !dir.exists("renv")) {
  renv::init(bare = TRUE, restart = FALSE)
}

lib <- .libPaths()[1]
cat("project library:", lib, "\n")

# Binaries first. ggplot2 arrives at its current version here and is pinned
# down to 3.5.2 afterwards.
binaries <- c("nlme", "ggnewscale", "patchwork", "dplyr", "ape",
              "BiocManager")
utils::install.packages(binaries, lib = lib, type = "binary")

if (!requireNamespace("BiocManager", quietly = TRUE)) stop("BiocManager missing")
BiocManager::install(c("treeio", "ggtree", "ggtreeExtra"),
                     lib = lib, type = "binary", ask = FALSE, update = FALSE)

# ggplot2 3.5.2 is pure R, so it builds without a compiler.
utils::install.packages(
  "https://cran.r-project.org/src/contrib/Archive/ggplot2/ggplot2_3.5.2.tar.gz",
  lib = lib, repos = NULL, type = "source")

renv::snapshot(prompt = FALSE)

for (p in c("ggplot2", "ggtree", "ggtreeExtra", "treeio", "ggnewscale",
            "patchwork", "dplyr", "ape", "nlme")) {
  cat(p, as.character(packageVersion(p, lib.loc = lib)), "\n")
}
