# Does anything about climate or the growing season explain genetic distance
# once place and sampling time are both held?
#
# A partial Mantel holds one covariate. This question has two that matter at
# once: where a genome was sampled and when. scripts/124, 128 and 130 therefore
# each hold the single covariate that most threatens the variable being tested,
# which is defensible but is not the test the question asks for. Multiple
# regression on distance matrices fits every predictor at once and returns a
# coefficient for each, with permutation P-values, which is the standard tool in
# landscape genetics for exactly this.
#
# Three models, so that place and time are separated rather than mixed:
#
#   place   Dgen ~ Dgeo + Dclim_normal + Dseason_normal
#           does climate or the season at the SITE add beyond distance
#   time    Dgen ~ Dyear + Dclim_anom + Dseason_anom
#           does the DEVIATION in the sampling year add beyond sampling time
#   full    every predictor together
#
# Collinearity is reported, not assumed away: the script prints the correlation
# between every pair of predictor matrices before fitting, because climate,
# season and distance covary strongly across this range and a coefficient read
# without those numbers beside it would be read too confidently.
#
# The caution from scripts/121, 124, 128 and 130 carries. Every matrix is built
# on the same genomes whose relatedness the manuscript corrects for, so these are
# associations, not effects of climate or the season on anything.
#
# Inputs   results/msv_timetree.nex
#          results/tables/climate_year_matched.csv            (scripts/127)
#          results/tables/growing_season_per_accession.csv    (scripts/129)
#          results/tables/table_s1_accessions.csv
# Outputs  results/tables/mrm_climate_season.csv
#          results/tables/mrm_climate_season_collinearity.csv
#
# Run      Rscript scripts/132_mrm_climate_season.R

suppressPackageStartupMessages({
  library(ape)
  library(ecodist)
  library(geosphere)
})

SEED  <- 20261222
NPERM <- 999
CVARS <- c("t_mean", "t_seasonal_range", "precip_annual_mm", "rh_mean")
SVARS <- c("onset_after_anchor", "season_days", "season_rain_mm", "dry_spells_7d")

tr <- read.nexus("results/msv_timetree.nex")
acc_of_tip <- sub("_.*$", "", tr$tip.label)

cy <- read.csv("results/tables/climate_year_matched.csv", stringsAsFactors = FALSE)
gs <- read.csv("results/tables/growing_season_per_accession.csv", stringsAsFactors = FALSE)
s1 <- read.csv("results/tables/table_s1_accessions.csv", stringsAsFactors = FALSE)
strain_of <- setNames(s1$strain, s1$accession)

# one table, only the genomes that carry every predictor, so all three models are
# fitted on an identical set and their coefficients can be compared
d <- merge(cy, gs[, c("accession", paste0(SVARS, "_normal"), paste0(SVARS, "_anom"))],
           by = "accession")
need <- c(CVARS, paste0(CVARS, "_anom"), paste0(SVARS, "_normal"), paste0(SVARS, "_anom"),
          "lat", "lon", "year")
d <- d[complete.cases(d[, need]), ]
cat(sprintf("genomes carrying every predictor: %d\n", nrow(d)))

fit <- function(keep_strain, label) {
  tips <- which(acc_of_tip %in% d$accession)
  if (!is.null(keep_strain)) tips <- tips[strain_of[acc_of_tip[tips]] %in% keep_strain]
  tips <- tips[!is.na(tips)]
  if (length(tips) < 20) return(NULL)
  sub <- keep.tip(tr, tr$tip.label[tips])
  k <- match(sub("_.*$", "", sub$tip.label), d$accession)

  P <- list(
    geo            = as.dist(distm(cbind(d$lon[k], d$lat[k]), fun = distHaversine) / 1000),
    year           = dist(d$year[k]),
    clim_normal    = dist(scale(d[k, paste0(CVARS, "_normal")])),
    clim_anom      = dist(scale(d[k, paste0(CVARS, "_anom")])),
    season_normal  = dist(scale(d[k, paste0(SVARS, "_normal")])),
    season_anom    = dist(scale(d[k, paste0(SVARS, "_anom")])))
  Dgen <- as.dist(cophenetic(sub))

  nm <- names(P)
  co <- do.call(rbind, lapply(seq_along(nm), function(i)
    do.call(rbind, lapply(seq_along(nm), function(j) if (i < j)
      data.frame(stratum = label, a = nm[i], b = nm[j],
                 r = round(cor(as.vector(P[[i]]), as.vector(P[[j]]),
                               method = "spearman"), 4))))))

  one <- function(terms, mlabel) {
    env <- list2env(c(P, list(Dgen = Dgen)))
    f <- as.formula(paste("Dgen ~", paste(terms, collapse = " + ")))
    set.seed(SEED)
    m <- MRM(f, data = env, nperm = NPERM, mrank = TRUE)   # rank-based, to match
                                                           # the Spearman Mantels
    cf <- as.data.frame(m$coef)
    data.frame(stratum = label, model = mlabel, genomes = length(tips),
               term = rownames(cf),
               coef = round(cf[[1]], 4), p_coef = signif(cf[[2]], 3),
               r2 = round(m$r.squared[[1]], 4), p_model = signif(m$F.test[[2]], 3))
  }

  list(coef = rbind(
         one(c("geo", "clim_normal", "season_normal"), "place"),
         one(c("year", "clim_anom", "season_anom"), "time"),
         one(nm, "full")),
       col = co)
}

res <- lapply(list(list(NULL, "all genomes with every predictor"),
                   list("A", "within strain A"),
                   list("B", "within strain B")),
              function(z) fit(z[[1]], z[[2]]))
res <- Filter(Negate(is.null), res)

coefs <- do.call(rbind, lapply(res, `[[`, "coef"))
cols  <- do.call(rbind, lapply(res, `[[`, "col"))
write.csv(coefs, "results/tables/mrm_climate_season.csv", row.names = FALSE)
write.csv(cols,  "results/tables/mrm_climate_season_collinearity.csv", row.names = FALSE)
print(coefs, row.names = FALSE)
cat("\n--- collinearity between predictor matrices (Spearman) ---\n")
print(cols, row.names = FALSE)
cat("\nwrote results/tables/mrm_climate_season.csv\n")
cat("wrote results/tables/mrm_climate_season_collinearity.csv\n")
