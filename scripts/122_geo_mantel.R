# Isolation by distance: does genetic separation track geographic separation?
#
# The companion to scripts/121. That asks whether carriers of one breakpoint
# signature are sampled close together. This asks the prior question about the
# genomes themselves, which is whether two genomes sampled far apart are more
# diverged, because a yes is what would make a signature local in the first place.
#
# Genetic distance is patristic distance on the dated tree, in years of separation
# through the most recent common ancestor. Geographic distance is great-circle
# distance between sampling points. The test is a Mantel test on the two distance
# matrices, Spearman, because neither relation is assumed linear.
#
# The upper tail is the right one here: isolation by distance predicts a POSITIVE
# correlation, genomes further apart being more diverged. vegan::mantel reports
# that tail by default.
#
# The strain split dominates this virus, so the test is repeated within strain A
# on its own. A whole-sample correlation can be produced by strains occupying
# different regions, which is a different statement from geography structuring
# variation inside the strain that causes the disease.
#
# Inputs   results/msv_timetree.nex
#          data/processed/msv_metadata.csv      (lat_lon)
#          results/tables/table_s1_accessions.csv  (strain)
# Output   results/tables/geo_mantel.csv
#
# Run      Rscript scripts/122_geo_mantel.R

suppressPackageStartupMessages({
  library(ape)
  library(vegan)
  library(geosphere)
})

SEED <- 20261222
R_MANTEL <- 999   # 999 is the usual Mantel default; the floor on P is 0.001

tr <- read.nexus("results/msv_timetree.nex")
acc_of_tip <- sub("_.*$", "", tr$tip.label)

meta <- read.csv("data/processed/msv_metadata.csv", stringsAsFactors = FALSE)
parse_ll <- function(s) {
  m <- regmatches(s, regexec("^\\s*([0-9.]+)\\s*([NS])\\s+([0-9.]+)\\s*([EW])\\s*$", s))[[1]]
  if (length(m) != 5) return(c(NA_real_, NA_real_))
  c(as.numeric(m[2]) * ifelse(m[3] == "N", 1, -1),
    as.numeric(m[4]) * ifelse(m[5] == "E", 1, -1))
}
ll <- t(vapply(meta$lat_lon, parse_ll, numeric(2)))
lat_of <- setNames(ll[, 1], meta$accession)
lon_of <- setNames(ll[, 2], meta$accession)

s1 <- read.csv("results/tables/table_s1_accessions.csv", stringsAsFactors = FALSE)
strain_of <- setNames(s1$strain, s1$accession)   # bare letters: A, B, F, unassigned

run_mantel <- function(keep_strain, label) {
  tips <- which(!is.na(lat_of[acc_of_tip]))
  if (!is.null(keep_strain)) tips <- tips[strain_of[acc_of_tip[tips]] %in% keep_strain]
  tips <- tips[!is.na(tips)]
  if (length(tips) < 20) {
    return(data.frame(stratum = label, genomes = length(tips), mantel_r = NA, p_value = NA,
                      median_geo_km = NA, median_gen_years = NA))
  }
  sub <- keep.tip(tr, tr$tip.label[tips])
  acc <- sub("_.*$", "", sub$tip.label)
  Dgen <- cophenetic(sub)                                   # years of separation
  pts <- cbind(lon_of[acc], lat_of[acc])
  Dgeo <- distm(pts, fun = distHaversine) / 1000            # km
  dimnames(Dgeo) <- dimnames(Dgen)
  set.seed(SEED)
  m <- mantel(as.dist(Dgen), as.dist(Dgeo), method = "spearman",
              permutations = R_MANTEL)                      # upper tail: IBD
  data.frame(stratum = label, genomes = length(tips),
             mantel_r = round(m$statistic, 4), p_value = signif(m$signif, 3),
             median_geo_km = round(median(as.dist(Dgeo))),
             median_gen_years = round(median(as.dist(Dgen))))
}

res <- rbind(run_mantel(NULL, "all genomes with coordinates"),
             run_mantel("A", "within strain A"),
             run_mantel("B", "within strain B"))
write.csv(res, "results/tables/geo_mantel.csv", row.names = FALSE)
print(res, row.names = FALSE)
cat("\nwrote results/tables/geo_mantel.csv\n")
