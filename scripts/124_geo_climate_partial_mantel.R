# Does climate explain genetic distance beyond geographic distance?
#
# scripts/122 shows isolation by distance: genomes sampled further apart are more
# diverged. Distance and climate covary across this range, so a climate signal on
# its own would say nothing. The question that is not already answered is whether
# climate adds anything once distance is held, which is what a partial Mantel
# test is for.
#
# Climate distance is the Euclidean distance between the scaled long-run normals
# from scripts/123: mean temperature, seasonal temperature range, annual
# precipitation and mean relative humidity. The four are scaled to unit variance
# first, because 2,000 mm of rain and 15 degrees C cannot be added raw.
#
# The caution from scripts/121 applies here too. Both matrices are built on the
# same genomes whose relatedness is what the manuscript corrects for, so a partial
# Mantel reports association, not an effect of climate on anything.
#
# Inputs   results/msv_timetree.nex
#          results/tables/climate_normals.csv   (scripts/123)
#          results/tables/table_s1_accessions.csv
# Output   results/tables/geo_climate_partial_mantel.csv
#
# Run      Rscript scripts/124_geo_climate_partial_mantel.R

suppressPackageStartupMessages({
  library(ape)
  library(vegan)
  library(geosphere)
})

SEED <- 20261222
# 199 permutations, not the 999 used in scripts/122. mantel.partial recomputes a
# partial rank correlation over more than 300,000 pairs at every permutation, and
# at 999 the three strata did not finish inside forty minutes. 199 is a valid
# permutation test with a floor on P of 0.005, which is enough to separate an
# association from none; it is not enough to quote P as an exact value, so the
# table reports the floor where it is reached.
R_MANTEL <- 199

tr <- read.nexus("results/msv_timetree.nex")
acc_of_tip <- sub("_.*$", "", tr$tip.label)

cl <- read.csv("results/tables/climate_normals.csv", stringsAsFactors = FALSE)
s1 <- read.csv("results/tables/table_s1_accessions.csv", stringsAsFactors = FALSE)
strain_of <- setNames(s1$strain, s1$accession)   # bare letters: A, B, F, unassigned

run <- function(keep_strain, label) {
  tips <- which(acc_of_tip %in% cl$accession)
  if (!is.null(keep_strain)) tips <- tips[strain_of[acc_of_tip[tips]] %in% keep_strain]
  tips <- tips[!is.na(tips)]
  if (length(tips) < 20) {
    return(data.frame(stratum = label, genomes = length(tips),
                      r_gen_geo = NA, p_gen_geo = NA, r_gen_clim = NA, p_gen_clim = NA,
                      r_gen_clim_given_geo = NA, p_gen_clim_given_geo = NA,
                      r_geo_clim = NA))
  }
  sub <- keep.tip(tr, tr$tip.label[tips])
  acc <- sub("_.*$", "", sub$tip.label)
  k <- match(acc, cl$accession)

  Dgen <- as.dist(cophenetic(sub))
  Dgeo <- as.dist(distm(cbind(cl$lon[k], cl$lat[k]), fun = distHaversine) / 1000)
  Z <- scale(cl[k, c("t_mean", "t_seasonal_range", "precip_annual_mm", "rh_mean")])
  Dclim <- dist(Z)

  set.seed(SEED)
  a <- mantel(Dgen, Dgeo, method = "spearman", permutations = R_MANTEL)
  set.seed(SEED)
  b <- mantel(Dgen, Dclim, method = "spearman", permutations = R_MANTEL)
  set.seed(SEED)
  c3 <- mantel.partial(Dgen, Dclim, Dgeo, method = "spearman", permutations = R_MANTEL)
  set.seed(SEED)
  d <- mantel(Dgeo, Dclim, method = "spearman", permutations = R_MANTEL)

  data.frame(stratum = label, genomes = length(tips),
             r_gen_geo = round(a$statistic, 4), p_gen_geo = signif(a$signif, 3),
             r_gen_clim = round(b$statistic, 4), p_gen_clim = signif(b$signif, 3),
             r_gen_clim_given_geo = round(c3$statistic, 4),
             p_gen_clim_given_geo = signif(c3$signif, 3),
             r_geo_clim = round(d$statistic, 4))
}

res <- rbind(run(NULL, "all genomes with climate"),
             run("A", "within strain A"),
             run("B", "within strain B"))
write.csv(res, "results/tables/geo_climate_partial_mantel.csv", row.names = FALSE)
print(res, row.names = FALSE)
cat("\nwrote results/tables/geo_climate_partial_mantel.csv\n")
