#!/usr/bin/env Rscript
# 64: no in-image titles/subtitles (text moves to captions) plus small layout fixes over 49_fig6_threshold_depth_v2.R; no number changes.
# Figure 6: a caution about threshold-defined modules. NOT evidence about
# recombination.
#
#   Rscript scripts/41_fig6v4_threshold_depth.R [project_root]
#
#   a  the dated 933-tip tree. Branches inside a module at the T = 650 yr cut
#      are blue, the backbone above the cut is black; vertical lines mark the
#      heights that three identity cuts correspond to (T/2 above the tips).
#   b  number of groups K against the cut T, from the clade-cut formula R1 of
#      notes/23 (filled) and from complete linkage (open); the two cuts that
#      return the observed 17 and 12 modules are marked.
#   c  the depth-only expectation. With no exchange at all and clustering done
#      exactly as for the real modules, the number of module combinations N and
#      of coincident changes Delta have the distributions shown (scenario C of
#      the no-exchange run, 18,000 draws; dark = the 2,014 draws that hit 12
#      and 17 modules). Panel c is the only change from 64: it reads the
#      18,000-draw file in place of the 200-draw one, so the panel and the
#      supplement's no-exchange table describe the same run. No other
#      number or layout changes.
#      Observed N = 20 and Delta = 9 are the dashed lines.
#
# Inputs: results/msv_timetree.nex, results/tables/threshold_depth_*.csv
# Output: results/figures/fig6v4_threshold_depth.png / .pdf
#         results/tables/fig6v4_threshold_depth_check.csv
# Check before drawing: the clade-cut formula recomputed on the tree must give
# the K of threshold_depth_clade_cut_real_tree.csv at every T of that table
# (it uses the tree's own cophenetic distances). R1 needs an ultrametric tree;
# this one is near-ultrametric (root-to-tip sd 9 yr), which is why the cut is
# trusted only for T >= 250 yr.

desc_tips <- function(phy) {   # tip indices below every node (replaces phangorn::Descendants(..., "tips"); verified identical on both trees)
  nt <- ape::Ntip(phy); pp <- ape::prop.part(phy); lab <- attr(pp, "labels"); idx <- match(lab, phy$tip.label)
  c(as.list(seq_len(nt)), lapply(unclass(pp)[seq_len(phy$Nnode)], function(v) idx[v]))
}
suppressMessages({library(ape); library(treeio); library(ggtree); library(ggplot2)
                  library(patchwork); library(dplyr)})
args <- commandArgs(TRUE)
proj <- if (length(args) >= 1) args[1] else normalizePath(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
setwd(proj)
T_DIR <- "results/tables"

bt <- read.beast("results/msv_timetree.nex")
phy <- as.phylo(bt)
tb <- as_tibble(bt)
nt <- Ntip(phy); root <- nt + 1
root_year <- as.numeric(tb$date[tb$node == root])
stopifnot(nt == 933, abs(sum(phy$edge.length) - 43197.5) < 1)

# delta(v): largest patristic distance between two tips below v
D <- cophenetic.phylo(phy)
desc <- desc_tips(phy)
delta <- c(rep(0, nt), vapply((nt + 1):(nt + phy$Nnode),
                              function(v) max(D[desc[[v]], desc[[v]]]), numeric(1)))
kids <- tabulate(phy$edge[, 1], nbins = nt + phy$Nnode)
K_clade <- function(T) 1 + sum((kids[(nt + 1):(nt + phy$Nnode)] - 1)[delta[(nt + 1):(nt + phy$Nnode)] > T])

cut_tab <- read.csv(file.path(T_DIR, "threshold_depth_clade_cut_real_tree.csv"))
got <- vapply(cut_tab$T_years, K_clade, numeric(1))
chk <- data.frame(T_years = cut_tab$T_years, K_table = cut_tab$K_clade, K_recomputed = got,
                  ok = got == cut_tab$K_clade)
write.csv(chk, file.path(T_DIR, "fig6v4_threshold_depth_check.csv"), row.names = FALSE)
print(chk)
stopifnot(all(chk$ok))

mean_tip_depth <- mean(node.depth.edgelength(phy)[1:nt])
cuts <- c(350, 650, 1000)
Kcut <- vapply(cuts, K_clade, numeric(1))
stopifnot(Kcut[2] == 17, Kcut[3] == 12)

# ------------------------------------------------------------------ panel a
col_in <- "#0072B2"; col_bb <- "#222222"
pa <- ggtree(bt, linewidth = 0.18)
pa$data$inside <- delta[pa$data$node] <= 650 & pa$data$node != root
pa <- pa + aes(colour = inside) +
  scale_colour_manual(values = c(`TRUE` = col_in, `FALSE` = col_bb), guide = "none")
xline <- mean_tip_depth - cuts / 2
for (i in seq_along(cuts))
  pa <- pa + geom_vline(xintercept = xline[i], colour = "#D55E00", linewidth = 0.35,
                        linetype = c("dotted", "dashed", "solid")[i])
brk <- seq(0, 1400, 400)
pa <- pa + scale_x_continuous(breaks = brk, labels = round(root_year + brk),
                              expand = expansion(mult = c(0.01, 0.02))) +
  theme_tree2(base_size = 7) + theme(axis.text = element_text(size = 6, colour = "black"), axis.title = element_text(size = 7)) + labs(x = "calendar year (tree, dated)") +
  annotate("text", x = xline, y = nt * 1.045, label = sprintf("T = %d yr\nK = %d", cuts, Kcut),
           size = 2.2, colour = "#D55E00", lineheight = 0.9, vjust = 0) +
  coord_cartesian(clip = "off", ylim = c(0, nt)) +
  theme(plot.margin = margin(14, 4, 2, 2), axis.line.x = element_line(linewidth = 0.3),
        axis.text.x = element_text(colour = "black"))

# ------------------------------------------------------------------ panel b
pb <- ggplot(cut_tab, aes(T_years)) +
  geom_line(aes(y = K_clade), colour = "#222222", linewidth = 0.4) +
  geom_point(aes(y = K_clade), colour = "#222222", size = 1.3) +
  geom_point(aes(y = K_complete_linkage), shape = 1, colour = "#D55E00", size = 1.7) +
  geom_hline(yintercept = c(12, 17), linetype = "dotted", colour = "#777777", linewidth = 0.3) +
  annotate("text", x = 1500, y = c(12, 17) + 3, label = c("12 capsid modules", "17 replication modules"),
           hjust = 1, size = 2.2, colour = "#555555") +
  scale_y_log10(breaks = c(5, 10, 20, 50, 100)) +
  labs(x = "patristic cut T (years)",
       y = "groups K(T)") +
  theme_classic(base_size = 7) +
  theme(plot.subtitle = element_text(size = 6, colour = "#444444"),
        axis.text = element_text(colour = "black"))

# ------------------------------------------------------------------ panel c
sim <- read.csv(file.path(T_DIR, "noex_null_all_draws.csv"))
sim <- sim[sim$scenario %in% c("A", "C", "A_JC"), ]
sim$K_cap <- as.integer(sim$K_cap); sim$K_rep <- as.integer(sim$K_rep)
sim$N <- as.integer(sim$N); sim$Delta <- as.integer(sim$Delta)
stopifnot(nrow(sim) == 54000)
C <- sim[sim$scenario == "C", ]
stopifnot(nrow(C) == 18000)
Cc <- C[C$K_cap == 12 & C$K_rep == 17, ]
# the conditioned set reported in the supplement's no-exchange table: 2,014 draws, N = 17 in 1,982, 18 in 31, 19 in 1
stopifnot(nrow(Cc) == 2014, sum(Cc$N == 17) == 1982, sum(Cc$N == 18) == 31,
          sum(Cc$N == 19) == 1, all(Cc$N + Cc$Delta == 28), sum(Cc$N >= 20) == 0)
stopifnot(sum(C$N >= 20) == 41)
stopifnot(nrow(sim[sim$K_cap == 12 & sim$K_rep == 17, ]) == 2014)
long <- rbind(data.frame(stat = "combinations N", val = C$N, cond = FALSE),
              data.frame(stat = "coincident changes Delta", val = C$Delta, cond = FALSE))
longc <- rbind(data.frame(stat = "combinations N", val = Cc$N),
               data.frame(stat = "coincident changes Delta", val = Cc$Delta))
obs <- data.frame(stat = c("combinations N", "coincident changes Delta"), val = c(20, 9))
long$stat <- factor(long$stat, levels = obs$stat); longc$stat <- factor(longc$stat, levels = obs$stat)
obs$stat <- factor(obs$stat, levels = obs$stat)
pc <- ggplot(long, aes(val)) +
  geom_bar(fill = "#BBBBBB", width = 0.8) +
  geom_bar(data = longc, fill = "#222222", width = 0.8) +
  geom_vline(data = obs, aes(xintercept = val), colour = "#D55E00", linetype = "dashed", linewidth = 0.5) +
  geom_text(data = obs, aes(x = val, y = Inf, label = paste("observed", val)),
            colour = "#D55E00", size = 2.2, vjust = 1.4, hjust = c(1.08, -0.08)) +
  facet_wrap(~stat, scales = "free_x") + scale_x_continuous(expand = expansion(mult = c(0.12, 0.12))) +
  labs(x = NULL, y = "simulated no-exchange screens") +
  theme_classic(base_size = 7) +
  theme(strip.background = element_blank(), strip.text = element_text(size = 7),
        plot.subtitle = element_text(size = 6, colour = "#444444"),
        axis.text = element_text(colour = "black"))

fig <- pa / (pb + pc + plot_layout(widths = c(1, 1.5))) +
  plot_layout(heights = c(1.5, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 10))
ggsave("results/figures/fig6v4_threshold_depth.png", fig, width = 7.2, height = 6.6, dpi = 400, bg = "white")
ggsave("results/figures/fig6v4_threshold_depth.pdf", fig, width = 7.2, height = 6.6, bg = "white")
cat(R.version.string, "| ggtree", as.character(packageVersion("ggtree")), "| treeio",
    as.character(packageVersion("treeio")), "| ape", as.character(packageVersion("ape")),
    "| ggplot2", as.character(packageVersion("ggplot2")), "| patchwork",
    as.character(packageVersion("patchwork")), "\n")
