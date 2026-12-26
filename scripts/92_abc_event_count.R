#!/usr/bin/env Rscript
# ABC estimate of the true topology-changing event count K for the real
# 933-genome screen, combining every n = 933 known-truth scenario
# (notes/30 section 4). Package abc 2.2.2 (Csillery, Francois & Blum 2012,
# Methods Ecol Evol 3:475), local-linear regression adjustment
# (Beaumont, Zhang & Balding 2002, Genetics 162:2025).
#
#   Rscript scripts/92_abc_event_count.R \
#     results/tables/abc_reference.csv results/tables/abc_reference_real.csv \
#     results/tables/abc_event_count
#
# Parameter: log K. Summaries: log D, logit top_share, sing_share. The prior is
# the reference table itself, i.e. the mix of scenarios that was simulated,
# so the result is conditional on that design and is reported as such.

suppressPackageStartupMessages(library(abc))
set.seed(20261211)
a <- commandArgs(trailingOnly = TRUE)
ref <- read.csv(a[1]); real <- read.csv(a[2]); out <- a[3]
logit <- function(p) log(p / (1 - p))
# a screen with one signature has top_share = 1; clip half a row from the edge
clip <- function(p, m) pmin(pmax(p, 0.5 / m), 1 - 0.5 / m)

sumstat <- function(d) data.frame(logD = log(d$D), ltop = logit(clip(d$top_share, d$m)),
                                  sing = d$sing_share)
S <- sumstat(ref); s0 <- sumstat(real); P <- data.frame(logK = log(ref$K))

cat("reference rows", nrow(ref), " real:", unlist(real), "\n")
cat("real summaries inside reference range?\n")
for (v in names(S)) cat(sprintf("  %-5s real %.3f  ref %.3f..%.3f  (%d of %d ref rows >= real)\n",
    v, s0[[v]], min(S[[v]]), max(S[[v]]), sum(S[[v]] >= s0[[v]]), nrow(S)))

sets <- list(logD_only = "logD", logD_top = c("logD", "ltop"),
             all_three = c("logD", "ltop", "sing"))
tols <- c(0.3, 0.5, 0.8)
res <- list(); cvres <- list()
for (nm in names(sets)) {
  v <- sets[[nm]]
  for (tl in tols) {
    fit <- abc(target = s0[, v, drop = FALSE], param = P,
               sumstat = S[, v, drop = FALSE], tol = tl, method = "loclinear")
    k <- exp(fit$adj.values[, 1]); w <- fit$weights
    q <- function(p) { o <- order(k); cw <- cumsum(w[o]) / sum(w); k[o][which(cw >= p)[1]] }
    acc <- ref$scenario[fit$region]
    res[[length(res) + 1]] <- data.frame(summaries = nm, tol = tl,
      accepted = sum(fit$region), K_median = q(0.5), K_lo95 = q(0.025), K_hi95 = q(0.975),
      top_scenarios = paste(names(sort(table(acc), decreasing = TRUE))[1:3], collapse = ";"))
    # leave-one-out accuracy on the reference table itself
    cv <- cv4abc(param = P, sumstat = S[, v, drop = FALSE], nval = nrow(S),
                 tols = tl, method = "loclinear", statistic = "median")
    est <- as.matrix(cv$estim[[1]])[, 1]; tru <- cv$true[, 1]
    sel <- ref$K >= 20
    cvres[[length(cvres) + 1]] <- data.frame(summaries = nm, tol = tl,
      rmse_logK_all = sqrt(mean((est - tru)^2)),
      rmse_logK_K_ge_20 = sqrt(mean((est[sel] - tru[sel])^2)),
      bias_logK_K_ge_20 = mean(est[sel] - tru[sel]),
      cover_note = "point-estimate error only")
  }
}
res <- do.call(rbind, res); cvres <- do.call(rbind, cvres)
print(res, digits = 4); print(cvres, digits = 3)
write.csv(res, paste0(out, "_estimates.csv"), row.names = FALSE)
write.csv(cvres, paste0(out, "_cv.csv"), row.names = FALSE)

# per-scenario leave-one-out error for the full summary set, tol 0.5
cv <- cv4abc(param = P, sumstat = S, nval = nrow(S), tols = 0.5,
             method = "loclinear", statistic = "median")
ref$K_hat_loo <- exp(as.matrix(cv$estim[[1]])[, 1])
by <- do.call(rbind, lapply(split(ref, ref$scenario), function(d)
  data.frame(scenario = d$scenario[1], n = nrow(d),
             geo_mean_ratio = exp(mean(log(d$K_hat_loo / d$K))),
             min_ratio = min(d$K_hat_loo / d$K), max_ratio = max(d$K_hat_loo / d$K))))
print(by, digits = 3)
write.csv(by, paste0(out, "_cv_by_scenario.csv"), row.names = FALSE)
cat("abc", as.character(packageVersion("abc")), R.version.string, "\n")
