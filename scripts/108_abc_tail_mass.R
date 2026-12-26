#!/usr/bin/env Rscript
# Finding A6: how much posterior mass sits above K = 400, given that the ABC
# reference table was built only from draws with 30 <= K <= 500, so the
# posterior has no support outside that by construction.
#
# Reproduces the primary fit of scripts/92 exactly (same seed, summaries,
# tolerance, method) and reports the weighted posterior mass above a set of
# thresholds, plus where the accepted draws sit relative to the acceptance
# bounds. Writes one new table; scripts/92 is not touched.
#
#   Rscript scripts/108_abc_tail_mass.R
suppressPackageStartupMessages(library(abc))
set.seed(20261211)
ref  <- read.csv("results/tables/abc_reference_prior_only.csv")
real <- read.csv("results/tables/abc_reference_prior_only_real.csv")
logit <- function(p) log(p / (1 - p))
clip  <- function(p, m) pmin(pmax(p, 0.5 / m), 1 - 0.5 / m)
sumstat <- function(d) data.frame(logD = log(d$D), ltop = logit(clip(d$top_share, d$m)),
                                  sing = d$sing_share)
S <- sumstat(ref); s0 <- sumstat(real); P <- data.frame(logK = log(ref$K))
v <- c("logD", "ltop", "sing")

fit <- abc(target = s0[, v, drop = FALSE], param = P, sumstat = S[, v, drop = FALSE],
           tol = 0.5, method = "loclinear")
k <- exp(fit$adj.values[, 1]); w <- fit$weights / sum(fit$weights)
q <- function(p) { o <- order(k); cw <- cumsum(w[o]); k[o][which(cw >= p)[1]] }

cat(sprintf("reference K range: %.0f to %.0f (acceptance rule was 30 to 500)\n",
            min(ref$K), max(ref$K)))
cat(sprintf("accepted draws: %d of %d; posterior median %.1f, 95%% range %.1f-%.1f\n",
            sum(fit$region), nrow(ref), q(0.5), q(0.025), q(0.975)))
cat(sprintf("adjusted draws span %.1f to %.1f\n", min(k), max(k)))

thr <- c(274, 300, 400, 500, 600)
rows <- data.frame(threshold = thr,
                   posterior_mass_above = sapply(thr, function(t) sum(w[k > t])),
                   prior_mass_above = sapply(thr, function(t) mean(ref$K > t)))
rows$posterior_mass_above <- round(rows$posterior_mass_above, 4)
rows$prior_mass_above <- round(rows$prior_mass_above, 4)
print(rows)
write.csv(rows, "results/tables/abc_tail_mass.csv", row.names = FALSE)
cat("wrote results/tables/abc_tail_mass.csv\n")
