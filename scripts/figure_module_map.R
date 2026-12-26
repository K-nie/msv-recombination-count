#!/usr/bin/env Rscript
# Figure 1 for the module analysis (notes/15_module_map.md, notes/14_dating.md).
#
#   a  dated whole-genome tree, 933 tips, three tip strips (strain, capsid
#      module, replication module) and a bracket per strain that forms a block
#   b  capsid module x replication module cross-tabulation, counts
#   c  distinct module combinations against the per-lineage-year exchange rate,
#      with the observed count of 27 marked
#
#   Rscript scripts/figure_module_map.R             # panel a rectangular
#   Rscript scripts/figure_module_map.R circular    # panel a as a fan, rings
#
# Out: results/figures/msv_module_map.png
#      results/figures/msv_module_map_circular.png  (7.2 in wide, 400 dpi)
# No titles are drawn inside the panels; the panel letters are the only labels.

suppressMessages({
  library(treeio)
  library(ggtree)
  library(ggtreeExtra)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(ggnewscale)
})

proj <- normalizePath(file.path(dirname(sub("^--file=", "",
  grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
setwd(proj)

CIRCULAR <- "circular" %in% commandArgs(TRUE)
OUT <- if (CIRCULAR) "results/figures/msv_module_map_circular.png" else
  "results/figures/msv_module_map.png"
OBSERVED_COMBINATIONS <- 27   # notes/15_module_map.md, input-order run

base_size <- 7
theme_fig <- theme_bw(base_size = base_size, base_family = "sans") +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    axis.text = element_text(size = base_size - 1, colour = "black"),
    axis.title = element_text(size = base_size),
    legend.title = element_text(size = base_size - 1),
    legend.text = element_text(size = base_size - 2),
    legend.key.size = unit(0.22, "cm"),
    legend.margin = margin(0, 0, 0, 0),
    legend.box.spacing = unit(0.1, "cm"),
    plot.margin = margin(2, 2, 2, 2)
  )

# A 20-colour qualitative set. Modules are renumbered by size below so the
# large groups take the first, most separable colours.
qual <- c(
  "#4477AA", "#EE6677", "#228833", "#CCBB44", "#66CCEE", "#AA3377",
  "#BBBBBB", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2",
  "#D55E00", "#CC79A7", "#8E6C8A", "#6699CC", "#997700", "#994455",
  "#004488", "#DDAA33"
)

# ---------------------------------------------------------------- inputs

tree <- read.beast("results/msv_timetree.nex")
phy <- as.phylo(tree)
root_year <- as.numeric(as_tibble(tree)$date[as_tibble(tree)$node == ape::Ntip(phy) + 1])

mod <- read.csv("results/tables/module_clusters.csv", stringsAsFactors = FALSE)
stopifnot(all(mod$genome %in% phy$tip.label), nrow(mod) == length(phy$tip.label))

# Renumber modules by descending size, so group 1 is the largest. Keeps the
# legend ordered and the palette assignment stable across reruns.
relabel <- function(x) {
  lev <- names(sort(table(x), decreasing = TRUE))
  setNames(seq_along(lev), lev)
}
cap_key <- relabel(mod$cap_group)
rep_key <- relabel(mod$rep_group)
mod$cap <- factor(cap_key[as.character(mod$cap_group)], levels = seq_along(cap_key))
mod$rep <- factor(rep_key[as.character(mod$rep_group)], levels = seq_along(rep_key))

n_cap <- length(cap_key)
n_rep <- length(rep_key)

# ---------------------------------------------------------------- panel a

tree_depth <- max(ape::node.depth.edgelength(phy))

open_angle <- 9   # fan layout only: the wedge left open, where the years are written

p <- if (CIRCULAR) {
  ggtree(tree, layout = "fan", open.angle = open_angle,
         linewidth = 0.12, colour = "grey25")
} else {
  ggtree(tree, linewidth = 0.12, colour = "grey25")
}

# Strain, read from the strain token in each genome name (MSVA ... MSVK, or
# unassigned). module_cluster.py writes the unassigned genomes as SIS in
# module_clusters.csv; they are written unassigned here, which is how the
# genome names and the earlier phylogeny figure carry them
# (results/figures/msv_phylogeny_circular.png, whose colours these follow).
strain_lev <- c("A", "B", "C", "E", "F", "G", "H", "I", "J", "K", "unassigned")
ann <- mod
tok <- sub("^.*_(MSV[A-K]|unassigned)_.*$", "\\1", ann$genome)
ann$strain <- factor(sub("^MSV", "", tok), levels = strain_lev)
stopifnot(!any(is.na(ann$strain)))
ann$pos <- 1   # one column per strip; geom_fruit scales it to pwidth

strain_cols <- c(A = "#BBBBBB", B = "#1F6FB4", C = "#CC66A8", E = "#1B9E77",
                 F = "#E8A33D", G = "#56B4E9", H = "#8C510A", I = "#555555",
                 J = "#66C2A5", K = "#8E6FC0", unassigned = "#D55E00")

# A bracket and letter for every strain whose tips sit in one block of the tip
# order, drawn with ggtree::geom_striplab from the first and last tip of the
# block. The unassigned genomes are interleaved through the B and K region and
# have no block, so they are carried by the strip and the legend rather than
# bracketed across genomes that are not theirs; H is a single genome.
tipd <- p$data[p$data$isTip, ]
tipd$strain <- ann$strain[match(tipd$label, ann$genome)]
stopifnot(!any(is.na(tipd$strain)))

blocks <- tipd %>%
  group_by(strain) %>%
  summarise(n = dplyr::n(), lo = min(y), hi = max(y),
            taxa1 = label[which.min(y)], taxa2 = label[which.max(y)],
            .groups = "drop") %>%
  mutate(mid = (lo + hi) / 2, span = hi - lo + 1, label = as.character(strain)) %>%
  filter(n >= 2, span <= n + 2, strain != "unassigned") %>%
  arrange(mid)

# Strain brackets. Large blocks share one layer; the small strains (C, E, I,
# J, K) sit within about 25 tips of one another, so each gets its own layer
# with its letter stepped further out, which is the only way geom_striplab
# will separate them (offset.text is a parameter, not an aesthetic).
strain_brackets <- function(...) {
  big <- blocks %>% filter(n >= 10)
  small <- blocks %>% filter(n < 10)
  base_off <- tree_depth * 0.30
  c(
    list(geom_striplab(data = big,
                       mapping = aes(taxa1 = taxa1, taxa2 = taxa2, label = label),
                       offset = base_off, offset.text = tree_depth * 0.02,
                       barsize = 0.3, fontsize = 2, colour = "grey25",
                       barcolour = "grey25", align = TRUE, extend = 0.5, ...)),
    lapply(seq_len(nrow(small)), function(i) {
      geom_striplab(data = small[i, ],
                    mapping = aes(taxa1 = taxa1, taxa2 = taxa2, label = label),
                    offset = base_off,
                    offset.text = tree_depth * (0.02 + 0.025 * (i - 1)),
                    barsize = 0.3, fontsize = 2, colour = "grey25",
                    barcolour = "grey25", align = TRUE, extend = 0.5, ...)
    })
  )
}

strip_layers <- function(offset_first) {
  list(
    geom_fruit(data = ann, geom = geom_tile,
               mapping = aes(y = genome, x = pos, fill = strain),
               width = 60, offset = offset_first, pwidth = 0.035),
    scale_fill_manual(values = strain_cols, name = "strain", drop = FALSE,
                      guide = guide_legend(ncol = 1, order = 1)),
    new_scale_fill(),
    geom_fruit(data = ann, geom = geom_tile,
               mapping = aes(y = genome, x = pos, fill = cap),
               width = 60, offset = 0.035, pwidth = 0.035),
    scale_fill_manual(values = qual[seq_len(n_cap)], name = "capsid\nmodule",
                      guide = guide_legend(ncol = 2, order = 2)),
    new_scale_fill(),
    geom_fruit(data = ann, geom = geom_tile,
               mapping = aes(y = genome, x = pos, fill = rep),
               width = 60, offset = 0.035, pwidth = 0.035),
    scale_fill_manual(values = qual[seq_len(n_rep)], name = "replication\nmodule",
                      guide = guide_legend(ncol = 2, order = 3))
  )
}

if (!CIRCULAR) {
  # Calendar-year axis. ggtree's x is years since the root, root at root_year.
  breaks <- seq(800, 2000, by = 200)
  pa <- p +
    strip_layers(0.04) +
    strain_brackets(hjust = 0) +
    scale_x_continuous(name = "year",
                       breaks = breaks - root_year, labels = breaks) +
    annotate("segment", x = 0, xend = tree_depth, y = -8, yend = -8,
             linewidth = 0.3) +
    theme_fig +
    theme(axis.ticks.x = element_line(linewidth = 0.3),
          axis.text.y = element_blank(), axis.ticks.y = element_blank(),
          axis.title.y = element_blank(),
          panel.border = element_blank(),
          legend.position = "right")
} else {
  # In a fan the time axis becomes concentric circles, labelled once in the
  # open wedge. Years are drawn, nothing else.
  year_rings <- seq(1000, 2000, by = 250)
  ring_x <- year_rings - root_year
  n_tip <- length(phy$tip.label)

  pa <- p +
    geom_vline(xintercept = ring_x, colour = "grey88", linewidth = 0.2) +
    strip_layers(0.04) +
    strain_brackets(angle = "auto", horizontal = FALSE) +
    annotate("text", x = ring_x, y = n_tip + n_tip * open_angle / 720,
             label = year_rings, size = 1.7, colour = "grey35",
             family = "sans", hjust = 0.5) +
    theme_fig +
    theme(axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title = element_blank(), panel.border = element_blank(),
          legend.position = "right")
}

# ---------------------------------------------------------------- panel b

cross <- mod %>%
  count(cap, rep, name = "n", .drop = FALSE) %>%
  mutate(lab = ifelse(n > 0, as.character(n), ""))

pb <- ggplot(cross, aes(x = cap, y = rep)) +
  geom_tile(aes(fill = ifelse(n > 0, log10(n), NA_real_)),
            colour = "grey85", linewidth = 0.15) +
  geom_text(aes(label = lab, colour = n > 100), size = 1.55, family = "sans") +
  scale_fill_gradient(low = "#DCE6F1", high = "#0072B2", na.value = "white",
                      name = expression(log[10] * " genomes"),
                      guide = guide_colourbar(barwidth = unit(0.25, "cm"),
                                              barheight = unit(1.2, "cm"))) +
  scale_colour_manual(values = c("FALSE" = "black", "TRUE" = "white"),
                      guide = "none") +
  scale_x_discrete(name = "capsid module", expand = c(0, 0)) +
  scale_y_discrete(name = "replication module", expand = c(0, 0)) +
  coord_equal() +
  theme_fig +
  theme(panel.border = element_rect(colour = "grey60", linewidth = 0.3),
        legend.position = "right")

# ---------------------------------------------------------------- panel c

sim <- read.csv("results/tables/module_exchange_simulation.csv",
                stringsAsFactors = FALSE) %>%
  filter(theta_per_lineage_year > 0)   # log axis; the zero-rate run sits at 1 combination

pc <- ggplot(sim, aes(x = theta_per_lineage_year)) +
  geom_ribbon(aes(ymin = min, ymax = max), fill = "#4477AA", alpha = 0.18) +
  geom_hline(yintercept = OBSERVED_COMBINATIONS, linetype = "22",
             colour = "#CC3311", linewidth = 0.35) +
  geom_line(aes(y = median_distinct_combinations), colour = "#4477AA",
            linewidth = 0.45) +
  geom_point(aes(y = median_distinct_combinations), colour = "#4477AA",
             size = 0.7) +
  scale_x_log10(name = expression("exchange rate (" * lineage^-1 * " " * year^-1 * ")"),
                breaks = c(1e-5, 1e-4, 1e-3, 1e-2),
                labels = c(expression(10^-5), expression(10^-4),
                           expression(10^-3), expression(10^-2))) +
  annotation_logticks(sides = "b", outside = TRUE,
                      short = unit(0.04, "cm"), mid = unit(0.07, "cm"),
                      long = unit(0.1, "cm"), linewidth = 0.25) +
  coord_cartesian(clip = "off") +
  scale_y_continuous(name = "distinct module combinations",
                     breaks = c(0, 10, 20, 27, 30),
                     limits = c(0, 33), expand = c(0, 0)) +
  theme_fig +
  theme(panel.border = element_rect(colour = "grey60", linewidth = 0.3),
        plot.margin = margin(2, 4, 6, 2))

# ---------------------------------------------------------------- assemble

fig <- pa / (pb | pc) +
  plot_layout(heights = if (CIRCULAR) c(1.45, 1) else c(1.35, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 9, face = "bold", family = "sans",
                                hjust = 0, vjust = 1))

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
ggsave(OUT, fig, width = 7.2, height = if (CIRCULAR) 7.4 else 7.0,
       dpi = 400, units = "in", bg = "white")

cat("wrote ", OUT, "\n", sep = "")
cat("root year ", round(root_year, 1), "; capsid modules ", n_cap,
    "; replication modules ", n_rep, "; observed combinations ",
    sum(cross$n > 0), "\n", sep = "")
