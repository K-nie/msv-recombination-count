# Figure S7. Where the genomes were sampled, and what geography does and does not
# explain about the breakpoint signatures.
#
# Panel a   the 623 distinct sampling sites, sized by how many genomes sit at each
#           and coloured by strain, over a coastline from rnaturalearth
# Panel b   the clade-block sweep from scripts/121: the ratio of observed to null
#           within-signature separation against the number of blocks the cut makes
# Panel c   isolation by distance within strain A: patristic years against
#           great-circle kilometres, binned, from the matrices scripts/122 builds
# Panel d   the coefficients of the full distance-matrix regression from
#           scripts/132, across all genomes and within strain A, which is where
#           the growing-season term collapses
#
# No titles are drawn inside the panels. The lowercase panel letters are the only
# labels, per the figure convention used across this manuscript.
#
# Inputs   results/tables/climate_normals.csv                   (scripts/123)
#          results/tables/geo_clade_block_signature_exact.csv   (scripts/121)
#          results/tables/table_s1_accessions.csv
#          results/tables/mrm_climate_season.csv                (scripts/132)
#          results/msv_timetree.nex
# Output   figures/final_v3/figS7_geospatial_final.{png,pdf}
#
# Run      Rscript scripts/125_figS7_geospatial.R

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(dplyr)
  library(sf); library(rnaturalearth); library(ape); library(geosphere)
  library(tidyr)
})

OUT <- "figures/final_v3/figS7_geospatial_final"
base_size <- 7
theme_fig <- theme_bw(base_size = base_size, base_family = "sans") +
  theme(panel.grid.minor = element_blank(),
        panel.grid.major = element_line(linewidth = 0.15, colour = "grey92"),
        axis.text = element_text(size = base_size - 1, colour = "black"),
        axis.title = element_text(size = base_size),
        legend.title = element_text(size = base_size - 1),
        legend.text = element_text(size = base_size - 2),
        legend.key.size = unit(0.22, "cm"),
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(0.1, "cm"),
        plot.margin = margin(2, 2, 2, 2))
tol <- c("#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377", "#BBBBBB")

cl <- read.csv("results/tables/climate_normals.csv", stringsAsFactors = FALSE)
s1 <- read.csv("results/tables/table_s1_accessions.csv", stringsAsFactors = FALSE)
cb <- read.csv("results/tables/geo_clade_block_signature_exact.csv", stringsAsFactors = FALSE)

# ---- panel a: the sampling sites -------------------------------------------
cl$strain <- s1$strain[match(cl$accession, s1$accession)]
cl <- cl[!is.na(cl$strain), ]
keep <- c("A", "B", "F")
cl$grp <- ifelse(cl$strain %in% keep, paste0("MSV-", cl$strain), "other or unassigned")
cl$grp <- factor(cl$grp, levels = c("MSV-A", "MSV-B", "MSV-F", "other or unassigned"))
sites <- cl %>% count(lon, lat, grp, name = "genomes")

coast <- ne_countries(scale = "medium", returnclass = "sf")
pa <- ggplot() +
  geom_sf(data = coast, fill = "grey97", colour = "grey75", linewidth = 0.15) +
  geom_point(data = sites, aes(lon, lat, size = genomes, fill = grp),
             shape = 21, colour = "grey20", stroke = 0.15, alpha = 0.85) +
  coord_sf(xlim = c(-20, 60), ylim = c(-36, 30), expand = FALSE) +
  scale_fill_manual(values = tol[c(1, 2, 3, 7)], name = NULL) +
  scale_size_area(max_size = 3.2, breaks = c(1, 5, 20, 60), name = "genomes") +
  labs(x = "longitude", y = "latitude") +
  theme_fig +
  theme(legend.position = "right",
        legend.spacing.y = unit(0.05, "cm")) +
  guides(fill = guide_legend(override.aes = list(size = 2.2), order = 1),
         size = guide_legend(order = 2))

# ---- panel b: the clade-block sweep ----------------------------------------
# The two deepest cuts leave every genome in a block of its own, so no
# permutation is possible and the ratio of 1 is an artefact, not a result. They
# are drawn open and unjoined so the figure does not assert them.
cb$informative <- cb$blocks_with_two_or_more > 0
pb <- ggplot(cb, aes(blocks, ratio)) +
  geom_hline(yintercept = 1, linetype = "22", linewidth = 0.3, colour = "grey45") +
  geom_line(data = subset(cb, informative), linewidth = 0.35, colour = tol[1]) +
  geom_point(aes(shape = informative, fill = informative), size = 1.5,
             colour = tol[1], stroke = 0.3) +
  scale_shape_manual(values = c(`TRUE` = 21, `FALSE` = 4), guide = "none") +
  scale_fill_manual(values = c(`TRUE` = tol[1], `FALSE` = NA), guide = "none") +
  scale_x_log10(breaks = c(2, 5, 10, 50, 200, 800)) +
  scale_y_continuous(limits = c(0.45, 1.08)) +
  labs(x = "clade blocks the cut makes",
       y = "observed / null separation") +
  theme_fig

# ---- panel c: isolation by distance within strain A ------------------------
tr <- read.nexus("results/msv_timetree.nex")
acc <- sub("_.*$", "", tr$tip.label)
ok <- which(acc %in% cl$accession & s1$strain[match(acc, s1$accession)] == "A")
sub_tr <- keep.tip(tr, tr$tip.label[ok])
a2 <- sub("_.*$", "", sub_tr$tip.label)
k <- match(a2, cl$accession)
Dgen <- as.dist(cophenetic(sub_tr))
Dgeo <- as.dist(distm(cbind(cl$lon[k], cl$lat[k]), fun = distHaversine) / 1000)
dd <- data.frame(km = as.numeric(Dgeo), yr = as.numeric(Dgen))
# The median and the mean are both drawn, because they say different things.
# The median rises over the first few hundred kilometres and then flattens; the
# mean keeps climbing, because the share of pairs drawn from different
# sublineages grows with distance. Plotting only one of them would hide half of
# the pattern. The axis is logarithmic so the short-range rise is visible rather
# than compressed against the origin. Pairs at the same site are placed at
# 0.5 km so they can be shown on that axis.
dd$km_plot <- pmax(dd$km, 0.5)
brk <- c(0, 1, 10, 50, 150, 400, 800, 1500, 2500, 4000, Inf)
dd$bin <- cut(dd$km, brk, right = FALSE)
bb <- dd %>% group_by(bin) %>%
  summarise(mid = pmax(median(km), 0.5), med = median(yr), avg = mean(yr),
            n = n(), .groups = "drop") %>% filter(!is.na(bin))
bl <- tidyr::pivot_longer(bb, c(med, avg), names_to = "stat", values_to = "yr")
bl$stat <- factor(bl$stat, levels = c("med", "avg"),
                  labels = c("median", "mean"))
pc <- ggplot(bl, aes(mid, yr, colour = stat, shape = stat)) +
  geom_line(linewidth = 0.35) +
  geom_point(size = 1.4, fill = "white", stroke = 0.35) +
  scale_colour_manual(values = tol[c(1, 2)], name = NULL) +
  scale_shape_manual(values = c(21, 24), name = NULL) +
  scale_x_log10(breaks = c(1, 10, 100, 1000, 5000),
                labels = c("1", "10", "100", "1000", "5000")) +
  labs(x = "great-circle separation (km)", y = "patristic separation (years)") +
  theme_fig +
  theme(legend.position = c(0.22, 0.86),
        legend.background = element_rect(fill = "white", colour = NA),
        legend.key.height = unit(0.3, "cm"))

# --- panel d: the full regression's coefficients, two strata side by side -----
mr <- read.csv("results/tables/mrm_climate_season.csv", stringsAsFactors = FALSE)
mr <- mr[mr$model == "full" & mr$term != "Int" &
         mr$stratum %in% c("all genomes with every predictor", "within strain A"), ]
lab <- c(geo = "geographic distance", year = "collection-year difference",
         clim_normal = "climate normal", clim_anom = "climate anomaly",
         season_normal = "season normal", season_anom = "season anomaly")
mr$term_lab <- factor(lab[mr$term], levels = rev(lab))
mr$stratum  <- factor(mr$stratum,
                      levels = c("all genomes with every predictor", "within strain A"),
                      labels = c("all genomes", "strain A"))
# a filled point marks a term distinguishable from zero at the permutation level,
# so the reader does not have to carry a P column in their head
mr$sig <- ifelse(mr$p_coef <= 0.05, "P <= 0.05", "not distinguishable")

pd <- ggplot(mr, aes(coef, term_lab, colour = stratum, shape = sig)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey55") +
  geom_point(size = 1.5, stroke = 0.4, fill = "white",
             position = position_dodge(width = 0.55)) +
  scale_colour_manual(values = tol[c(1, 3)], name = NULL) +
  scale_shape_manual(values = c("P <= 0.05" = 19, "not distinguishable" = 21),
                     name = NULL) +
  labs(x = "regression coefficient", y = NULL) +
  theme_fig +
  theme(legend.position = "right",
        legend.spacing.y = unit(0.02, "cm"))

design <- pa / (pb | pc) / pd + plot_layout(heights = c(1.35, 1, 0.85)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = base_size + 1, face = "bold", family = "sans"))

ggsave(paste0(OUT, ".png"), design, width = 7.2, height = 8.3, dpi = 400, bg = "white")
ggsave(paste0(OUT, ".pdf"), design, width = 7.2, height = 8.3, bg = "white")
cat("  sites:", nrow(sites), " strain-A genomes in panel c:", length(ok), "\n")
cat("  wrote ", OUT, ".png and .pdf\n", sep = "")
