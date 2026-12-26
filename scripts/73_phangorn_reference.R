#!/usr/bin/env Rscript
# Needs phangorn 2.12.1 (CRAN macOS binary), kept OUT of the pinned renv library: it lives in
# renv/library-audit (with ape 5.8-1, fastmatch 1.1-8, quadprog 1.5-8, igraph 2.3.3, Matrix 1.7-5,
# lattice 0.22-9; the last three are invisible to an renv session from the system library), installed by
#   Rscript --vanilla -e '.libPaths("renv/library-audit"); utils::install.packages("phangorn",
#     lib = "renv/library-audit", type = "binary", repos = "https://cloud.r-project.org")'
# and renv.lock does not list it. The paths below are the cloud run's; on the Mac use
# scripts/73b_phangorn_reference_mac.R, which prepends that library with .libPaths().
# Reference implementation for the simulator audit: the same Jukes-Cantor
# process with gamma site rates down the same dated tree, simulated by
# phangorn::simSeq instead of by scripts/34. Discrete gamma categories and
# their weights come from phangorn's own discrete.gamma().
suppressPackageStartupMessages({library(ape); library(phangorn)})
args <- commandArgs(trailingOnly = TRUE)
reps <- if (length(args)) as.integer(args[1]) else 5
L <- 1057; MU <- 1.26e-4; ALPHA <- 1.0; KCAT <- 8

tr <- read.nexus("results/msv_timetree.nex")
cat("tips:", Ntip(tr), " total tree length (yr):", sum(tr$edge.length), "\n")
tr$edge.length <- tr$edge.length * MU          # years -> expected substitutions

g <- discrete.gamma(ALPHA, KCAT)               # category rates, equal weights
nper <- rep(L %/% KCAT, KCAT); nper[seq_len(L %% KCAT)] <- nper[seq_len(L %% KCAT)] + 1

set.seed(20261208)
out <- data.frame()
for (r in seq_len(reps)) {
  blocks <- lapply(seq_len(KCAT), function(i)
    as.character(simSeq(tr, l = nper[i], type = "DNA", rate = g[i])))
  m <- do.call(cbind, blocks)
  d <- dist.dna(as.DNAbin(m), model = "raw", pairwise.deletion = FALSE)
  seg <- sum(apply(m, 2, function(x) length(unique(x)) > 1))
  hc <- hclust(d, method = "complete"); K <- length(unique(cutree(hc, h = 0.06 + 1e-9)))
  out <- rbind(out, data.frame(simulator = "phangorn::simSeq", replicate = r - 1,
                               mean_p = mean(d), sd_p = sd(d),
                               p95_p = as.numeric(quantile(d, 0.95)),
                               segregating_sites = seg, modules_94pct = K))
  cat(sprintf("  ph  rep %2d  mean p %.5f  sd %.5f  q95 %.5f  seg %d  K %d\n",
              r - 1, mean(d), sd(d), quantile(d, 0.95), seg, K))
}
dir.create("results/simulator_audit", showWarnings = FALSE, recursive = TRUE)
write.csv(out, "results/simulator_audit/phangorn.csv", row.names = FALSE)
cat("phangorn", as.character(packageVersion("phangorn")),
    "ape", as.character(packageVersion("ape")), R.version.string, "\n")
