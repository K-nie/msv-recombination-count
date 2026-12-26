#!/usr/bin/env Rscript
# Export the dated genealogy as a flat edge list, so the module-exchange
# simulation and the combination-age table can both be built from it without
# re-parsing NEXUS.
#
#   Rscript scripts/18_module_exchange_sim.R
#
# Writes results/tables/timetree_edges.csv  (parent, child, length, is_tip, tip_label)
# and prints the branch-length budget the simulation is calibrated against.
#
# ape is the standard tool for this and is pinned in renv.lock; nothing here
# writes to the lockfile.

suppressPackageStartupMessages(library(ape))

tr <- read.nexus("results/msv_timetree.nex")
n  <- Ntip(tr)

# Node dates. LSD2 put the root at 704.349 (results/msv_timetree.lsd); depths
# from the root are in years, so absolute year is root + depth.
ROOT_YEAR <- 704.349
depth <- node.depth.edgelength(tr)
year  <- ROOT_YEAR + depth

lab <- c(tr$tip.label, rep(NA_character_, tr$Nnode))

edges <- data.frame(
  parent        = tr$edge[, 1],
  child         = tr$edge[, 2],
  length        = tr$edge.length,
  is_tip        = as.integer(tr$edge[, 2] <= n),
  parent_year   = year[tr$edge[, 1]],
  child_year    = year[tr$edge[, 2]],
  tip_label     = lab[tr$edge[, 2]],
  stringsAsFactors = FALSE
)

dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
write.csv(edges, "results/tables/timetree_edges.csv", row.names = FALSE)

ext <- edges$is_tip == 1
cat("tips                :", n, "\n")
cat("root node id        :", n + 1, "\n")
cat("total branch length :", round(sum(edges$length), 1), "\n")
cat("  external          :", round(sum(edges$length[ext]), 1), "\n")
cat("  internal          :", round(sum(edges$length[!ext]), 1), "\n")
cat("wrote results/tables/timetree_edges.csv\n")
