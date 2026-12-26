# Does climate in the sampling year track genetic distance?
#
# scripts/124 tested long-run normals. A normal is a property of the place, so
# that test and the isolation-by-distance test in scripts/122 are asking almost
# the same question twice, which is why it is reported there as a control. This
# script tests two variables a normal cannot carry.
#
#   sampling-year value    the climate each genome actually experienced, in its
#                          own collection year rather than a 39-year mean
#   sampling-year anomaly  that value minus the site's own normal, so the
#                          variable is a deviation and carries no information
#                          about where the site sits
#
# Each gets the covariate that actually confounds it, not a covariate by habit.
# The sampling-year VALUE is still mostly a property of place, so geographic
# distance is held. The ANOMALY is a within-site deviation and is close to
# orthogonal to place by construction (the script reports that correlation rather
# than assuming it); what confounds it is TIME, because two genomes collected in
# the same year share an anomaly exactly and are also likelier to sit close on
# the tree. So the anomaly is conditioned on the difference in collection year.
#
# No two-covariate test is run. vegan's mantel.partial takes one conditioning
# matrix, and the package whose multiple regression on distance matrices would
# take two (ecodist) cannot load in this library. Each test here holds the one
# covariate that threatens it, which is stated rather than hidden.
#
# The caution from scripts/121 and 124 carries: every matrix is built on the same
# genomes whose relatedness the manuscript corrects for, so these are
# associations, not effects of climate on anything.
#
# Inputs   results/msv_timetree.nex
#          results/tables/climate_year_matched.csv   (scripts/127)
#          results/tables/table_s1_accessions.csv
# Output   results/tables/climate_year_matched_mantel.csv
#
# Run      Rscript scripts/128_climate_year_matched_mantel.R

suppressPackageStartupMessages({
  library(ape)
  library(vegan)
  library(geosphere)
})

SEED <- 20261222
# 199, for the reason given in scripts/124: mantel.partial recomputes a partial
# rank correlation over more than 300,000 pairs at every permutation. The floor
# on P is 0.005 and the table reports the floor where it is reached.
R_MANTEL <- 199
VARS <- c("t_mean", "t_seasonal_range", "precip_annual_mm", "rh_mean")

tr <- read.nexus("results/msv_timetree.nex")
acc_of_tip <- sub("_.*$", "", tr$tip.label)

cy <- read.csv("results/tables/climate_year_matched.csv", stringsAsFactors = FALSE)
s1 <- read.csv("results/tables/table_s1_accessions.csv", stringsAsFactors = FALSE)
strain_of <- setNames(s1$strain, s1$accession)   # bare letters: A, B, F, unassigned

run <- function(keep_strain, label) {
  tips <- which(acc_of_tip %in% cy$accession)
  if (!is.null(keep_strain)) tips <- tips[strain_of[acc_of_tip[tips]] %in% keep_strain]
  tips <- tips[!is.na(tips)]
  if (length(tips) < 20) return(NULL)

  sub <- keep.tip(tr, tr$tip.label[tips])
  acc <- sub("_.*$", "", sub$tip.label)
  k <- match(acc, cy$accession)

  Dgen  <- as.dist(cophenetic(sub))
  Dgeo  <- as.dist(distm(cbind(cy$lon[k], cy$lat[k]), fun = distHaversine) / 1000)
  Dyear <- dist(cy$year[k])
  # scaled to unit variance before the Euclidean distance: 2,000 mm of rain and
  # 15 degrees C cannot be added raw
  Dval  <- dist(scale(cy[k, VARS]))
  Danom <- dist(scale(cy[k, paste0(VARS, "_anom")]))

  one <- function(Dclim, Dcov, clabel, covlabel) {
    set.seed(SEED); b  <- mantel(Dgen, Dclim, method = "spearman", permutations = R_MANTEL)
    set.seed(SEED); p  <- mantel.partial(Dgen, Dclim, Dcov, method = "spearman",
                                         permutations = R_MANTEL)
    set.seed(SEED); cc <- mantel(Dcov, Dclim, method = "spearman", permutations = R_MANTEL)
    data.frame(stratum = label, genomes = length(tips), climate = clabel,
               covariate = covlabel,
               r_gen_clim = round(b$statistic, 4), p_gen_clim = signif(b$signif, 3),
               r_gen_clim_given_cov = round(p$statistic, 4),
               p_gen_clim_given_cov = signif(p$signif, 3),
               r_cov_clim = round(cc$statistic, 4))
  }

  rbind(
    one(Dval,  Dgeo,  "sampling-year value",   "geographic distance"),
    one(Danom, Dyear, "sampling-year anomaly", "difference in collection year"),
    # the anomaly against geography, to show the covariate choice above was not
    # arbitrary: if this is near zero the anomaly carries no information on place
    local({ set.seed(SEED)
            z <- mantel(Dgeo, Danom, method = "spearman", permutations = R_MANTEL)
            data.frame(stratum = label, genomes = length(tips),
                       climate = "sampling-year anomaly",
                       covariate = "(anomaly against geography, diagnostic)",
                       r_gen_clim = NA, p_gen_clim = NA,
                       r_gen_clim_given_cov = NA, p_gen_clim_given_cov = NA,
                       r_cov_clim = round(z$statistic, 4)) }))
}

res <- do.call(rbind, list(run(NULL, "all genomes with climate"),
                           run("A", "within strain A"),
                           run("B", "within strain B")))
write.csv(res, "results/tables/climate_year_matched_mantel.csv", row.names = FALSE)
print(res, row.names = FALSE)
cat("\nwrote results/tables/climate_year_matched_mantel.csv\n")
