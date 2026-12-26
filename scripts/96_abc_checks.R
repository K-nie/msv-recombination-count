#!/usr/bin/env Rscript
# Checks on the prior-only ABC estimate of K (notes/30 section 6), package abc.
#  1. Interval coverage: for every reference screen in turn, treat it as the
#     observed data, run abc() on the other 298 (local-linear, tol 0.5, all
#     three summaries) and ask whether its true K lies inside the weighted 95%
#     posterior range. Nominal coverage is 0.95.
#  2. Model adequacy: gfit() goodness-of-fit (Lemaire et al. 2016, as
#     implemented in abc), i.e. is the real screen's summary vector typical of
#     the prior-drawn reference screens. 200 replicates (gfit samples without replacement, so at most the 299 rows).
#  3. Prior on K versus posterior, so the reader sees how much the data moved it.
#
#   Rscript scripts/96_abc_checks.R results/tables/abc_reference_prior_only.csv \
#     results/tables/abc_reference_prior_only_real.csv results/tables/abc_checks

suppressPackageStartupMessages(library(abc))
set.seed(20261213)
a <- commandArgs(trailingOnly = TRUE)
ref <- read.csv(a[1]); real <- read.csv(a[2]); out <- a[3]
logit <- function(p) log(p / (1 - p))
clip <- function(p, m) pmin(pmax(p, 0.5 / m), 1 - 0.5 / m)
ss <- function(d) data.frame(logD = log(d$D), ltop = logit(clip(d$top_share, d$m)),
                             sing = d$sing_share)
S <- ss(ref); s0 <- ss(real); P <- data.frame(logK = log(ref$K))
wq <- function(k, w, p) { o <- order(k); cw <- cumsum(w[o]) / sum(w); k[o][which(cw >= p)[1]] }

cov <- t(sapply(seq_len(nrow(S)), function(i) {
  f <- abc(target = S[i, ], param = P[-i, , drop = FALSE], sumstat = S[-i, ],
           tol = 0.5, method = "loclinear")
  k <- exp(f$adj.values[, 1]); w <- f$weights
  lo <- wq(k, w, 0.025); hi <- wq(k, w, 0.975); md <- wq(k, w, 0.5)
  c(K = ref$K[i], K_median = md, lo95 = lo, hi95 = hi,
    covered = as.numeric(ref$K[i] >= lo && ref$K[i] <= hi))
}))
cov <- as.data.frame(cov)
write.csv(cov, paste0(out, "_loo_coverage.csv"), row.names = FALSE)
cat(sprintf("LOO 95%% interval coverage: %d / %d = %.3f\n", sum(cov$covered),
            nrow(cov), mean(cov$covered)))
near <- cov$K >= 70 & cov$K <= 280
cat(sprintf("  among screens with true K 70-280: %d / %d = %.3f\n",
            sum(cov$covered[near]), sum(near), mean(cov$covered[near])))
cat(sprintf("  median relative width (hi-lo)/K: %.2f\n", median((cov$hi95 - cov$lo95) / cov$K)))

g <- gfit(target = s0, sumstat = S, nb.replicate = 200, tol = 0.5)
pv <- summary(g)$pvalue
cat(sprintf("goodness of fit (gfit, tol 0.5, 200 replicates): p = %.3f\n", pv))

f <- abc(target = s0, param = P, sumstat = S, tol = 0.5, method = "loclinear")
k <- exp(f$adj.values[, 1]); w <- f$weights
post <- c(median = wq(k, w, 0.5), lo95 = wq(k, w, 0.025), hi95 = wq(k, w, 0.975))
prior <- quantile(ref$K, c(0.5, 0.025, 0.975))
res <- data.frame(quantity = c("prior_K", "posterior_K"),
                  median = c(prior[1], post[1]), lo95 = c(prior[2], post[2]),
                  hi95 = c(prior[3], post[3]))
print(res, digits = 4)
write.csv(rbind(res, data.frame(quantity = c("loo_coverage_95", "gfit_p"),
                                median = c(mean(cov$covered), pv), lo95 = NA, hi95 = NA)),
          paste0(out, "_summary.csv"), row.names = FALSE)
cat("abc", as.character(packageVersion("abc")), R.version.string, "\n")
