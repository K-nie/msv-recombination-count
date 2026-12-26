#!/usr/bin/env Rscript
# Depth-only no-exchange null, run to the rule fixed in
# cluster/depth_null/STATISTIC.md before this ran.
#
# Each half's module label evolves down the dated tree as a discrete character
# under an equal-rates Markov model (ape::rTraitDisc), the two halves
# simulated INDEPENDENTLY on the same tree: free exchange with a realistic
# genealogy. This is the model of scripts/module_null_tree.R; only the number
# of draws and the conditioning change.
#
# A draw is RETAINED when it returns exactly 12 capsid-side and 17
# replication-side modules, the observed counts. The run continues until at
# least 2,000 retained draws exist, capped at 400,000 attempts.
#
# Statistics per draw: N, the occupied combinations of the two labels across
# tips; and Delta, the branches on which both labels change at once, from the
# minimum-change reconstruction of each label and of the pair
# (Delta = s_cap + s_rep - s_joint), counted with phangorn::parsimony on the
# same tree, which is the Sankoff count with unit costs.
#
#   Rscript depth_null.R <tree.nex> <out_prefix> [target_retained] [max_draws]
suppressPackageStartupMessages({library(ape); library(phangorn)})

args <- commandArgs(trailingOnly = TRUE)
tree_path <- args[1]
out       <- args[2]
TARGET    <- if (length(args) >= 3) as.integer(args[3]) else 2000L
MAXDRAW   <- if (length(args) >= 4) as.integer(args[4]) else 400000L
K_CAP <- 12L; K_REP <- 17L          # the observed module counts: the retain rule
N_OBS <- 20L; D_OBS <- 9L           # the observed statistics
SEED  <- 20261217L
set.seed(SEED)

tr <- read.nexus(tree_path)
tr$edge.length[tr$edge.length < 0] <- 0      # LSD2 leaves a few tiny negatives
nt <- Ntip(tr)
cat(sprintf("tree: %d tips, total length %.1f\n", nt, sum(tr$edge.length)))

# switch rates calibrated as in scripts/module_null_tree.R: the rate whose
# median realised state count matches the observed count for that half
RATES <- 10^seq(-5, -2, length.out = 25)
sim_char <- function(k, rate)
  as.integer(rTraitDisc(tr, model = "ER", k = k, rate = rate,
                        states = seq_len(k), root.value = 1))
calibrate <- function(k_obs, label, reps = 40L) {
  med <- sapply(RATES, function(r)
    median(sapply(seq_len(reps), function(i) length(unique(sim_char(k_obs, r))))))
  best <- RATES[which.min((med - k_obs)^2)]
  cat(sprintf("%s: rate %.3g -> median %d states (observed %d)\n",
              label, best, as.integer(med[which.min((med - k_obs)^2)]), k_obs))
  best
}
rate_cap <- calibrate(K_CAP, "capsid side")
rate_rep <- calibrate(K_REP, "replication side")

pars <- function(x) {
  d <- phyDat(matrix(as.character(x), nrow = length(x), dimnames = list(tr$tip.label, NULL)),
              type = "USER", levels = sort(unique(as.character(x))))
  as.numeric(parsimony(tr, d, method = "sankoff"))
}

retained <- data.frame(); tried <- 0L; all_rows <- list()
while (nrow(retained) < TARGET && tried < MAXDRAW) {
  tried <- tried + 1L
  x <- sim_char(K_CAP, rate_cap); y <- sim_char(K_REP, rate_rep)
  kx <- length(unique(x)); ky <- length(unique(y))
  n_comb <- length(unique(paste(x, y)))
  keep <- (kx == K_CAP && ky == K_REP)
  delta <- NA_real_
  if (keep) delta <- pars(x) + pars(y) - pars(paste(x, y))
  all_rows[[length(all_rows) + 1L]] <- data.frame(draw = tried, cap_states = kx,
      rep_states = ky, N = n_comb, Delta = delta, retained = keep)
  if (keep) retained <- rbind(retained, data.frame(draw = tried, N = n_comb, Delta = delta))
  if (tried %% 5000L == 0L)
    cat(sprintf("  %d attempted, %d retained\n", tried, nrow(retained)), file = stderr())
}
d_all <- do.call(rbind, all_rows)
cat(sprintf("\nattempted %d, retained %d (%.3f)\n", tried, nrow(retained), nrow(retained) / tried))

p_high <- function(o, x) (1 + sum(x >= o)) / (1 + length(x))
p_low  <- function(o, x) (1 + sum(x <= o)) / (1 + length(x))
summ <- data.frame(
  quantity   = c("N", "Delta"),
  observed   = c(N_OBS, D_OBS),
  retained_n = nrow(retained),
  median     = c(median(retained$N), median(retained$Delta)),
  lo         = c(min(retained$N), min(retained$Delta)),
  hi         = c(max(retained$N), max(retained$Delta)),
  p_conditional = c(p_high(N_OBS, retained$N), p_low(D_OBS, retained$Delta)),
  uncond_median = c(median(d_all$N), median(d_all$Delta, na.rm = TRUE)),
  uncond_p      = c(p_high(N_OBS, d_all$N), NA_real_),
  attempted     = tried)
print(summ)
write.csv(retained, paste0(out, "_retained.csv"), row.names = FALSE)
write.csv(summ,     paste0(out, "_summary.csv"),  row.names = FALSE)
write.csv(d_all[seq_len(min(nrow(d_all), 50000L)), ], paste0(out, "_all_draws.csv"), row.names = FALSE)
cat("wrote", paste0(out, "_{retained,summary,all_draws}.csv\n"))
