#!/usr/bin/env Rscript
# Clade-aware tests of the SIR breakpoint enrichment.
#
# Why this exists. The published tests collapse the screen's 933 rows to
# distinct events, which removes the pseudoreplication a clade causes at the
# sequence level. They then treat those events as independent units: the
# permutation relocates whole events, and the interval is a cluster bootstrap
# over whole events. Events are not independent of each other. Two nested
# events in the same clade share ancestry. Nothing in the manuscript tested
# whether that dependence changes the result.
#
# Two questions, in order.
#
#   1. Is there any dependence to correct? If breakpoint position and SIR
#      occupancy carry no phylogenetic signal across events, treating events as
#      independent is justified by the data and not only assumed. Mantel tests
#      between the patristic distance separating two events on the dated tree
#      and the distance between their breakpoints answer this.
#
#   2. Does the enrichment survive if the unit of resampling is the clade
#      rather than the event? A clade-block bootstrap answers this. The blocks
#      are the clades of a slice of the dated tree, which is the same
#      lineages-through-time cut used in section 2.6. The slice height is swept,
#      because the number of independent blocks, and so the width of the
#      interval, depends on how deep the cut is.
#
# An event's position on the tree is the most recent common ancestor of the
# genomes carrying it, which is where the event sits in the ancestry by
# construction: every carrier descends from the lineage the event happened on.
#
# Inputs   results/tables/event_clade_table_<level>.csv  (scripts/114)
#          results/tables/event_clade_constants_<level>.csv
#          results/msv_timetree.nwk
# Output   results/tables/clade_aware_breakpoint_tests_<level>.csv
#
# Run      Rscript scripts/115_clade_aware_breakpoint_tests.R [level]

suppressPackageStartupMessages({
  library(ape)
  library(vegan)
})

args <- commandArgs(trailingOnly = TRUE)
level <- if (length(args) >= 1) args[1] else "strain_pair_bp"
stopifnot(level %in% c("strain_pair_bp", "signature_exact"))

SEED <- 20261222
R_MANTEL <- 9999
R_BOOT <- 10000

ev <- read.csv(sprintf("results/tables/event_clade_table_%s.csv", level),
               stringsAsFactors = FALSE)
const <- read.csv(sprintf("results/tables/event_clade_constants_%s.csv", level),
                  stringsAsFactors = FALSE)
tr <- read.tree("results/msv_timetree.nwk")

L <- const$alignment_length
p0 <- const$p0_informative_site
fold_obs <- const$fold_informative_site
n_ev <- nrow(ev)
stopifnot(n_ev == const$events)

# The fold, recomputed from per-event SIR hits. It must reproduce the value
# scripts/114 read out of scripts/50b before any resampling is trusted.
fold_of <- function(hits) (sum(hits) / (2 * length(hits))) / p0
stopifnot(abs(fold_of(ev$sir_hits) - fold_obs) < 1e-4)

# ---- each event's node on the dated tree -----------------------------------
carriers <- strsplit(ev$carriers, ";", fixed = TRUE)
stopifnot(all(unlist(carriers) %in% tr$tip.label))

ntip <- length(tr$tip.label)
ev_node <- integer(n_ev)
for (i in seq_len(n_ev)) {
  tips <- carriers[[i]]
  ev_node[i] <- if (length(tips) == 1L) {
    match(tips, tr$tip.label)
  } else {
    getMRCA(tr, tips)
  }
}
stopifnot(!any(is.na(ev_node)))

# Patristic distance between every pair of nodes, tips and internal alike.
nd <- dist.nodes(tr)
D_phy <- as.dist(nd[ev_node, ev_node])

# ---- question 1: is there phylogenetic signal in the breakpoints? ----------
# Circular distance between two columns of the alignment.
circ <- function(a, b) pmin(abs(a - b), L - abs(a - b))

# Distance between two events' breakpoint pairs: the smaller of the two ways of
# matching one event's breakpoints to the other's, since the pair is unordered.
bp_dist <- matrix(0, n_ev, n_ev)
for (i in seq_len(n_ev)) {
  for (j in seq_len(n_ev)) {
    d1 <- circ(ev$bp1[i], ev$bp1[j]) + circ(ev$bp2[i], ev$bp2[j])
    d2 <- circ(ev$bp1[i], ev$bp2[j]) + circ(ev$bp2[i], ev$bp1[j])
    bp_dist[i, j] <- min(d1, d2)
  }
}
D_bp <- as.dist(bp_dist)

# The statistic the fold is built from is how many of an event's two breakpoints
# land in the SIR, so its signal is tested directly as well.
D_sir <- dist(ev$sir_hits, method = "manhattan")

set.seed(SEED)
m_bp <- mantel(D_phy, D_bp, method = "spearman", permutations = R_MANTEL)
set.seed(SEED)
m_sir <- mantel(D_phy, D_sir, method = "spearman", permutations = R_MANTEL)

# ---- question 2: clade-block bootstrap -------------------------------------
# Slice the dated tree at height h from the root. Every lineage crossing the
# slice defines one clade. An event whose node sits at or below the slice falls
# inside exactly one of them. An event whose node is older than the slice is not
# nested in any single clade and is left as a block of its own, which is the
# conservative choice: it adds an independent unit rather than borrowing one.
root_depth <- node.depth.edgelength(tr)        # root-to-node distance
total_depth <- max(root_depth[seq_len(ntip)])
parent_of <- integer(ntip + tr$Nnode)
parent_of[tr$edge[, 2]] <- tr$edge[, 1]
root <- ntip + 1L
parent_of[root] <- NA_integer_

ancestors_of <- function(v) {
  out <- integer(0)
  while (!is.na(parent_of[v]) && parent_of[v] != 0L) {
    v <- parent_of[v]
    out <- c(out, v)
  }
  out
}
anc_list <- lapply(ev_node, function(v) c(v, ancestors_of(v)))

blocks_at <- function(h) {
  # nodes whose edge crosses height h
  crossing <- tr$edge[, 2][root_depth[tr$edge[, 1]] < h & root_depth[tr$edge[, 2]] >= h]
  b <- integer(n_ev)
  for (i in seq_len(n_ev)) {
    hit <- crossing[crossing %in% anc_list[[i]]]
    b[i] <- if (length(hit) == 1L) hit else -i   # older than the slice
  }
  b
}

boot_fold <- function(b) {
  ub <- unique(b)
  idx_by_block <- split(seq_len(n_ev), b)
  out <- numeric(R_BOOT)
  for (r in seq_len(R_BOOT)) {
    pick <- sample(ub, length(ub), replace = TRUE)
    idx <- unlist(idx_by_block[as.character(pick)], use.names = FALSE)
    out[r] <- fold_of(ev$sir_hits[idx])
  }
  out
}

fracs <- c(0.25, 0.40, 0.50, 0.60, 0.75, 0.90)
rows <- list()
set.seed(SEED)
for (f in fracs) {
  h <- f * total_depth
  b <- blocks_at(h)
  nb <- length(unique(b))
  bf <- boot_fold(b)
  ci <- unname(quantile(bf, c(0.025, 0.975)))
  rows[[length(rows) + 1]] <- data.frame(
    level = level,
    test = "clade_block_bootstrap",
    slice_fraction_of_root_depth = f,
    blocks = nb,
    events_older_than_slice = sum(b < 0),
    largest_block_events = max(table(b)),
    fold_observed = round(fold_obs, 3),
    ci_lo = round(ci[1], 3),
    ci_hi = round(ci[2], 3),
    excludes_one = ci[1] > 1,
    resamples = R_BOOT,
    seed = SEED,
    stringsAsFactors = FALSE
  )
}

# The event-level bootstrap the manuscript reports, recomputed here on the same
# per-event hits, so the clade-block intervals are read against it rather than
# against a number from another script.
set.seed(SEED)
ev_boot <- replicate(R_BOOT, fold_of(ev$sir_hits[sample.int(n_ev, n_ev, TRUE)]))
ci_ev <- unname(quantile(ev_boot, c(0.025, 0.975)))
rows[[length(rows) + 1]] <- data.frame(
  level = level, test = "event_bootstrap_reference",
  slice_fraction_of_root_depth = NA_real_, blocks = n_ev,
  events_older_than_slice = NA_integer_, largest_block_events = 1L,
  fold_observed = round(fold_obs, 3),
  ci_lo = round(ci_ev[1], 3), ci_hi = round(ci_ev[2], 3),
  excludes_one = ci_ev[1] > 1, resamples = R_BOOT, seed = SEED,
  stringsAsFactors = FALSE
)

mant <- data.frame(
  level = level,
  test = c("mantel_phylo_vs_breakpoint", "mantel_phylo_vs_sir_hits"),
  slice_fraction_of_root_depth = NA_real_,
  blocks = NA_integer_,
  events_older_than_slice = NA_integer_,
  largest_block_events = NA_integer_,
  fold_observed = c(round(m_bp$statistic, 4), round(m_sir$statistic, 4)),
  ci_lo = NA_real_, ci_hi = NA_real_,
  excludes_one = c(m_bp$signif < 0.05, m_sir$signif < 0.05),
  resamples = R_MANTEL, seed = SEED,
  stringsAsFactors = FALSE
)
mant$P <- c(m_bp$signif, m_sir$signif)

out <- rbind(cbind(do.call(rbind, rows), P = NA_real_), mant)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
op <- sprintf("results/tables/clade_aware_breakpoint_tests_%s.csv", level)
write.csv(out, op, row.names = FALSE)

cat("level:", level, " events:", n_ev, " fold:", fold_obs, "\n")
cat("tree depth (root to tip):", round(total_depth, 2), "\n\n")
cat("Mantel, patristic vs breakpoint distance: rho =",
    round(m_bp$statistic, 4), " P =", m_bp$signif, "\n")
cat("Mantel, patristic vs SIR hit distance:    rho =",
    round(m_sir$statistic, 4), " P =", m_sir$signif, "\n\n")
print(out[out$test != "mantel_phylo_vs_breakpoint" &
          out$test != "mantel_phylo_vs_sir_hits",
          c("test", "slice_fraction_of_root_depth", "blocks",
            "events_older_than_slice", "largest_block_events",
            "fold_observed", "ci_lo", "ci_hi", "excludes_one")],
      row.names = FALSE)
cat("\nwrote", op, "\n")
