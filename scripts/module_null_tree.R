#!/usr/bin/env Rscript
# A phylogeny-aware null for the capsid / replication module pairing.
#
# The genome-level permutation null in scripts/module_association.py holds both
# margins fixed, so it tests the pairing and not the module sizes. What it
# cannot fix is that 933 MSV genomes are not 933 independent observations: they
# descend from one genealogy, large parts of it near-clonal, so a permutation
# that scatters replication modules uniformly over tips destroys far more
# structure than free reassortment would. It is the upper bound on
# significance, not the test.
#
# This script supplies the test. Each half's module label is simulated as a
# discrete character evolving down the dated tree under an equal-rates Markov
# model (ape::rTraitDisc), the two halves simulated INDEPENDENTLY of each
# other on the SAME tree. That is free exchange with a realistic genealogy:
# modules are inherited clonally and switch at some rate, but which capsid
# module a lineage carries says nothing about its replication module. Two
# independent characters on a shared tree still agree somewhat by common
# descent, which is exactly the inflation the permutation null misses.
#
# The switching rate per half is not free. It is calibrated on a grid so the
# simulated character reproduces the observed marginal shape of that half:
# the number of distinct modules realised across tips and the share of
# genomes in the largest module. Results are reported at the calibrated rate
# AND across the whole rate grid, because the rate is the one knob that could
# be tuned to produce a desired answer.
#
# Usage:
#   Rscript scripts/module_null_tree.R [partition_csv] [nsim]
#     partition_csv  default results/tables/module_clusters_deterministic.csv
#                    (pass results/tables/module_clusters.csv for the greedy
#                     input-order partition behind notes/15)
#     nsim           default 1000
#
# Writes results/tables/module_null_tree.csv       (the test, and the rate sweep)
#        results/tables/module_null_tree_draws.csv (per-simulation draws)

suppressMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
part_csv <- if (length(args) >= 1) args[1] else "results/tables/module_clusters_deterministic.csv"
nsim     <- if (length(args) >= 2) as.integer(args[2]) else 1000
set.seed(1)

TREE <- "results/msv_timetree.nex"   # dated, years (the .nwk is substitution units)
RATES <- 10^seq(-4, 0, length.out = 13)   # switches per lineage-year, grid
CALIB_SIM <- 50                           # simulations per rate during calibration

# ---------------------------------------------------------------- inputs

tr <- read.nexus(TREE)
if (!is.rooted(tr)) stop("the dated tree must be rooted")
tr$edge.length[tr$edge.length < 0] <- 0   # LSD can return tiny negatives
part <- read.csv(part_csv, stringsAsFactors = FALSE)
stopifnot(all(c("genome", "cap_group", "rep_group") %in% names(part)))
if (!setequal(part$genome, tr$tip.label))
  stop("tip labels and partition genomes do not match")
part <- part[match(tr$tip.label, part$genome), ]
cap <- part$cap_group
rep_ <- part$rep_group
cat(sprintf("%d tips; root-to-tip %.1f years; %d capsid and %d replication modules\n",
            Ntip(tr), max(node.depth.edgelength(tr)),
            length(unique(cap)), length(unique(rep_))))

# ---------------------------------------------------------------- statistics

n_combinations <- function(a, b) length(unique(paste(a, b, sep = "/")))

# Adjusted Rand index, Hubert & Arabie (1985). Cross-checked against
# sklearn.metrics.adjusted_rand_score on this dataset; see the README.
ari <- function(a, b) {
  tab <- table(a, b)
  s <- function(x) sum(choose(x, 2))
  idx <- s(as.vector(tab))
  ea <- s(rowSums(tab)); eb <- s(colSums(tab))
  n2 <- choose(sum(tab), 2)
  expected <- ea * eb / n2
  mx <- (ea + eb) / 2
  if (isTRUE(all.equal(mx, expected))) return(0)
  (idx - expected) / (mx - expected)
}

largest_share <- function(x) max(table(x)) / length(x)
n_states <- function(x) length(unique(x))

obs <- list(combinations = n_combinations(cap, rep_), ari = ari(cap, rep_),
            cap_states = n_states(cap), rep_states = n_states(rep_),
            cap_share = largest_share(cap), rep_share = largest_share(rep_))
cat(sprintf("observed: %d combinations, ARI %.3f, largest capsid module %.3f, largest replication module %.3f\n",
            obs$combinations, obs$ari, obs$cap_share, obs$rep_share))

# ---------------------------------------------------------------- simulation

sim_character <- function(k, rate) {
  as.integer(rTraitDisc(tr, model = "ER", k = k, rate = rate,
                        states = seq_len(k), root.value = 1))
}

# ---------------------------------------------------------------- calibration

calibrate <- function(k_obs, share_obs, label) {
  rows <- data.frame()
  for (r in RATES) {
    st <- sh <- numeric(CALIB_SIM)
    for (i in seq_len(CALIB_SIM)) {
      x <- sim_character(k_obs, r)
      st[i] <- n_states(x); sh[i] <- largest_share(x)
    }
    rows <- rbind(rows, data.frame(rate = r, states = median(st),
                                   share = median(sh)))
  }
  # match both summaries on a comparable scale: states relative to the
  # observed count, largest-module share on its own 0-1 scale
  loss <- ((rows$states - k_obs) / k_obs)^2 + (rows$share - share_obs)^2
  best <- rows[which.min(loss), ]
  cat(sprintf("%s: calibrated rate %.3g switches/lineage-year -> median %d states (observed %d), median largest share %.3f (observed %.3f)\n",
              label, best$rate, as.integer(best$states), k_obs, best$share, share_obs))
  list(rate = best$rate, sweep = rows)
}

cat("\ncalibrating the switch rate per half\n")
cal_cap <- calibrate(obs$cap_states, obs$cap_share, "capsid side")
cal_rep <- calibrate(obs$rep_states, obs$rep_share, "replication side")

# ---------------------------------------------------------------- the test

draw <- function(rate_cap, rate_rep, nsim) {
  comb <- integer(nsim); a <- numeric(nsim)
  cs <- integer(nsim); rs <- integer(nsim)
  csh <- numeric(nsim); rsh <- numeric(nsim)
  for (i in seq_len(nsim)) {
    x <- sim_character(obs$cap_states, rate_cap)
    y <- sim_character(obs$rep_states, rate_rep)
    comb[i] <- n_combinations(x, y); a[i] <- ari(x, y)
    cs[i] <- n_states(x); rs[i] <- n_states(y)
    csh[i] <- largest_share(x); rsh[i] <- largest_share(y)
  }
  data.frame(combinations = comb, ari = a, cap_states = cs, rep_states = rs,
             cap_share = csh, rep_share = rsh)
}

cat(sprintf("\nsimulating %d independent capsid/replication pairs on the dated tree\n", nsim))
d <- draw(cal_cap$rate, cal_rep$rate, nsim)
p_low  <- function(o, x) (1 + sum(x <= o)) / (length(x) + 1)
p_high <- function(o, x) (1 + sum(x >= o)) / (length(x) + 1)

q <- function(x) quantile(x, c(0.025, 0.5, 0.975), names = FALSE)
qc <- q(d$combinations); qa <- q(d$ari)
cat(sprintf("combinations: observed %d, null median %.0f [%.0f, %.0f], p = %.3g\n",
            obs$combinations, qc[2], qc[1], qc[3], p_low(obs$combinations, d$combinations)))
cat(sprintf("ARI:          observed %.3f, null median %.3f [%.3f, %.3f], p = %.3g\n",
            obs$ari, qa[2], qa[1], qa[3], p_high(obs$ari, d$ari)))
cat(sprintf("null marginals: median %d capsid and %d replication modules realised, largest shares %.3f and %.3f\n",
            as.integer(median(d$cap_states)), as.integer(median(d$rep_states)),
            median(d$cap_share), median(d$rep_share)))

# ---------------------------------------------------------------- rate sweep

cat("\nsweeping the switch rate (both halves at the same multiple of their calibrated rate)\n")
sweep <- data.frame()
for (m in c(0.1, 0.25, 0.5, 1, 2, 4, 10)) {
  s <- draw(cal_cap$rate * m, cal_rep$rate * m, max(200, nsim %/% 5))
  sweep <- rbind(sweep, data.frame(
    rate_multiple = m, rate_cap = cal_cap$rate * m, rate_rep = cal_rep$rate * m,
    null_median_combinations = median(s$combinations),
    null_2.5pct_combinations = quantile(s$combinations, 0.025, names = FALSE),
    null_median_ari = median(s$ari),
    null_median_cap_states = median(s$cap_states),
    null_median_rep_states = median(s$rep_states),
    null_median_cap_share = median(s$cap_share),
    null_median_rep_share = median(s$rep_share),
    p_combinations = p_low(obs$combinations, s$combinations),
    p_ari = p_high(obs$ari, s$ari),
    simulations = nrow(s)))
  cat(sprintf("  rate x %-5g: null combinations median %5.0f, null ARI %.3f, p(combinations) %.3g, p(ARI) %.3g\n",
              m, median(s$combinations), median(s$ari),
              p_low(obs$combinations, s$combinations), p_high(obs$ari, s$ari)))
}

# ---------------------------------------------------------------- output

out <- data.frame(
  partition = basename(part_csv),
  statistic = c("distinct_combinations", "adjusted_rand_index"),
  observed = c(obs$combinations, obs$ari),
  null_2.5pct = c(qc[1], qa[1]), null_median = c(qc[2], qa[2]),
  null_97.5pct = c(qc[3], qa[3]),
  p_one_sided = c(p_low(obs$combinations, d$combinations), p_high(obs$ari, d$ari)),
  direction_tested = c("low", "high"),
  simulations = nsim,
  rate_cap = cal_cap$rate, rate_rep = cal_rep$rate,
  obs_cap_states = obs$cap_states, obs_rep_states = obs$rep_states,
  null_cap_states = median(d$cap_states), null_rep_states = median(d$rep_states),
  obs_cap_share = obs$cap_share, obs_rep_share = obs$rep_share,
  null_cap_share = median(d$cap_share), null_rep_share = median(d$rep_share))
tag <- if (grepl("deterministic", part_csv)) "deterministic" else "greedy"
f <- function(x) sprintf("results/tables/module_null_tree_%s_%s.csv", x, tag)
write.csv(out, f("test"), row.names = FALSE)
write.csv(sweep, f("rate_sweep"), row.names = FALSE)
write.csv(cbind(partition = basename(part_csv), d), f("draws"), row.names = FALSE)
cat(sprintf("\nwrote %s, %s, %s\n", f("test"), f("rate_sweep"), f("draws")))
