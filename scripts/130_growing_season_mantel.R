# Do the growing-season variables track genetic distance?
#
# scripts/124 tested long-run climate normals and scripts/128 tested climate in
# the sampling year. Both work on monthly temperature, rainfall and humidity,
# which are not the variables a maize-infecting virus moves through. The season
# variables from scripts/129 are: when the rains start, how long the season runs,
# how much falls inside it and how often it is broken by a dry spell of a week or
# more. These set when maize is in the ground and when the leafhopper vector has
# a green host, so they are the agro-ecological variables the question actually
# names.
#
# Two matrices, each with the covariate that threatens it, as in scripts/128.
# The site NORMAL is a property of place, so geographic distance is held. The
# sampling-year ANOMALY is a within-site deviation, so the difference in
# collection year is held, and the anomaly is also reported against geography so
# that choice can be checked rather than taken on trust.
#
# The caution from scripts/121, 124 and 128 carries: every matrix is built on the
# same genomes whose relatedness the manuscript corrects for, so these are
# associations, not effects of the season on anything.
#
# Inputs   results/msv_timetree.nex
#          results/tables/growing_season_per_accession.csv   (scripts/129)
#          results/tables/table_s1_accessions.csv
# Output   results/tables/growing_season_mantel.csv
#
# Run      Rscript scripts/130_growing_season_mantel.R

suppressPackageStartupMessages({
  library(ape)
  library(vegan)
  library(geosphere)
})

SEED <- 20261222
R_MANTEL <- 199           # as in scripts/124 and 128; floor on P is 0.005
VARS <- c("onset_after_anchor", "season_days", "season_rain_mm", "dry_spells_7d")

tr <- read.nexus("results/msv_timetree.nex")
acc_of_tip <- sub("_.*$", "", tr$tip.label)

gs <- read.csv("results/tables/growing_season_per_accession.csv", stringsAsFactors = FALSE)
s1 <- read.csv("results/tables/table_s1_accessions.csv", stringsAsFactors = FALSE)
strain_of <- setNames(s1$strain, s1$accession)

run <- function(dat, vars, cov_kind, clabel, keep_strain, label) {
  ok <- complete.cases(dat[, vars]) & !is.na(dat$lat)
  if (cov_kind == "year") ok <- ok & !is.na(dat$year)
  d <- dat[ok, , drop = FALSE]
  tips <- which(acc_of_tip %in% d$accession)
  if (!is.null(keep_strain)) tips <- tips[strain_of[acc_of_tip[tips]] %in% keep_strain]
  tips <- tips[!is.na(tips)]
  if (length(tips) < 20) {
    return(data.frame(stratum = label, genomes = length(tips), variables = clabel,
                      covariate = cov_kind, r_gen_season = NA, p_gen_season = NA,
                      r_gen_season_given_cov = NA, p_gen_season_given_cov = NA,
                      r_cov_season = NA, r_season_geo = NA))
  }
  sub <- keep.tip(tr, tr$tip.label[tips])
  acc <- sub("_.*$", "", sub$tip.label)
  k   <- match(acc, d$accession)

  Dgen <- as.dist(cophenetic(sub))
  Dgeo <- as.dist(distm(cbind(d$lon[k], d$lat[k]), fun = distHaversine) / 1000)
  Dsea <- dist(scale(d[k, vars]))        # scaled first: days and mm do not add raw
  Dcov <- if (cov_kind == "year") dist(d$year[k]) else Dgeo

  set.seed(SEED); b  <- mantel(Dgen, Dsea, method = "spearman", permutations = R_MANTEL)
  set.seed(SEED); p  <- mantel.partial(Dgen, Dsea, Dcov, method = "spearman",
                                       permutations = R_MANTEL)
  set.seed(SEED); cc <- mantel(Dcov, Dsea, method = "spearman", permutations = R_MANTEL)
  set.seed(SEED); gg <- mantel(Dgeo, Dsea, method = "spearman", permutations = R_MANTEL)

  data.frame(stratum = label, genomes = length(tips), variables = clabel,
             covariate = if (cov_kind == "year") "difference in collection year"
                         else "geographic distance",
             r_gen_season = round(b$statistic, 4), p_gen_season = signif(b$signif, 3),
             r_gen_season_given_cov = round(p$statistic, 4),
             p_gen_season_given_cov = signif(p$signif, 3),
             r_cov_season = round(cc$statistic, 4),
             r_season_geo = round(gg$statistic, 4))
}

res <- do.call(rbind, c(
  lapply(list(list(NULL, "all genomes with season variables"),
              list("A", "within strain A"),
              list("B", "within strain B")),
         function(z) run(gs, paste0(VARS, "_normal"), "geo",
                         "site normal", z[[1]], z[[2]])),
  lapply(list(list(NULL, "all genomes with season variables"),
              list("A", "within strain A"),
              list("B", "within strain B")),
         function(z) run(gs, paste0(VARS, "_anom"), "year",
                         "sampling-year anomaly", z[[1]], z[[2]]))))

write.csv(res, "results/tables/growing_season_mantel.csv", row.names = FALSE)
print(res, row.names = FALSE)
cat("\nwrote results/tables/growing_season_mantel.csv\n")
