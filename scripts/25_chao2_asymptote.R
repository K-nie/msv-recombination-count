#!/usr/bin/env Rscript
# Nonparametric asymptotic richness of the distinct-event set: how many
# distinct recombination events does the 933-genome screen's output imply
# exist, beyond the ones it actually resolved?
#
#   Rscript scripts/25_chao2_asymptote.R
#
# Reads  results/tables/recomb_event_incidence.csv   (written by script 20)
#        results/tables/recomb_subsample_screen.csv  (written by script 21)
# Writes results/tables/recomb_chao2.csv
#
# Why this estimator. An accumulation curve's asymptote can be fitted
# parametrically (script 23 does that with stats::nls and SSasymp), but the
# standard answer in this situation is an incidence-based nonparametric
# richness estimator, because the quantity has exactly the structure those
# estimators were built for: sampling units that each record the presence of
# one or more "species", and a question about how many species the sampling
# missed. Here the sampling units are recipient genomes and the species are
# distinct events. Chao2 uses the number of events seen in exactly one and in
# exactly two recipients; jackknife and bootstrap estimators are reported
# alongside it because they weight rare events differently and a reader should
# see whether the answer depends on that choice.
#
# vegan::specpool is used rather than a hand-written formula so the estimator
# and its standard error are the published implementation.
#
# IMPORTANT on scope. These estimators apply to the FIXED-DETECTION question:
# how many distinct events exist in the pool that the 933-genome screen's
# output samples from. They do NOT transfer to the re-detection curve, where
# the event set is re-derived at every sample size and a "species" is not a
# stable label across sampling units. The second block below applies them to
# replicate screens at a given sample size, where the sampling units are whole
# screens; that is a different and weaker question (how many events does a
# screen of size n have access to) and is labelled as such in the output.

suppressPackageStartupMessages({
  library(vegan)
})

root <- "."
if (!dir.exists(file.path(root, "results"))) {
  stop("run this from the project root: results/ not found")
}
tab <- function(...) file.path(root, "results", "tables", ...)

CRITERIA <- c("strain_pair", "strain_pair_bp", "signature_exact")

incidence_matrix <- function(df) {
  units <- sort(unique(df$unit))
  species <- sort(unique(df$event_key))
  m <- matrix(0L, nrow = length(units), ncol = length(species),
              dimnames = list(units, species))
  m[cbind(match(df$unit, units), match(df$event_key, species))] <- 1L
  m
}

rows <- list()

# ---- fixed detection: sampling units are recipient genomes -----------------
inc <- read.csv(tab("recomb_event_incidence.csv"), stringsAsFactors = FALSE)
names(inc)[names(inc) == "recipient"] <- "unit"

for (crit in CRITERIA) {
  d <- inc[inc$criterion == crit, c("unit", "event_key")]
  m <- incidence_matrix(d)
  sp <- specpool(m)
  # Q1 and Q2 are what Chao2 rests on; printing them lets a reader check
  # whether the estimate is being driven by a handful of singletons.
  freq <- colSums(m)
  rows[[length(rows) + 1]] <- data.frame(
    scope = "fixed detection (units = recipient genomes)",
    criterion = crit,
    sampling_units = nrow(m),
    observed = sp$Species,
    singletons_Q1 = sum(freq == 1),
    doubletons_Q2 = sum(freq == 2),
    chao2 = sp$chao, chao2_se = sp$chao.se,
    jack1 = sp$jack1, jack1_se = sp$jack1.se,
    jack2 = sp$jack2,
    boot = sp$boot, boot_se = sp$boot.se
  )
}

# ---- re-detection: sampling units are whole screens at one sample size -----
# Each replicate screen contributes the set of strain pairs it resolved. Only
# the strain-pair criterion is usable here: it is the one whose labels mean
# the same thing across independent screens. Breakpoint signatures are not
# comparable between screens because the parents, and so the breakpoint
# intervals, are re-estimated in each.
screen_path <- tab("recomb_subsample_screen.csv")
if (file.exists(screen_path)) {
  sc <- read.csv(screen_path, stringsAsFactors = FALSE)
  sc <- sc[sc$status == "ok" & !grepl("^farthest", sc$tag), ]
  for (size in sort(unique(sc$n))) {
    g <- sc[sc$n == size, ]
    if (nrow(g) < 3) next
    long <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
      keys <- strsplit(g$strain_pairs_listed[i], ";", fixed = TRUE)[[1]]
      keys <- keys[nzchar(keys)]
      if (!length(keys)) return(NULL)
      data.frame(unit = g$tag[i], event_key = keys, stringsAsFactors = FALSE)
    }))
    if (is.null(long)) next
    m <- incidence_matrix(long)
    sp <- specpool(m)
    freq <- colSums(m)
    rows[[length(rows) + 1]] <- data.frame(
      scope = sprintf("re-detection (units = replicate screens at n = %d)", size),
      criterion = "strain_pair",
      sampling_units = nrow(m),
      observed = sp$Species,
      singletons_Q1 = sum(freq == 1),
      doubletons_Q2 = sum(freq == 2),
      chao2 = sp$chao, chao2_se = sp$chao.se,
      jack1 = sp$jack1, jack1_se = sp$jack1.se,
      jack2 = sp$jack2,
      boot = sp$boot, boot_se = sp$boot.se
    )
  }
} else {
  message("re-detection table absent; reporting the fixed-detection block only")
}

out <- do.call(rbind, rows)
num <- sapply(out, is.numeric)
out[num] <- lapply(out[num], function(x) round(x, 2))
write.csv(out, tab("recomb_chao2.csv"), row.names = FALSE)
print(out, row.names = FALSE)
cat("\nvegan", as.character(packageVersion("vegan")), "\n")
cat("wrote", tab("recomb_chao2.csv"), "\n")
