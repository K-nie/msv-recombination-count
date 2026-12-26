#!/usr/bin/env Rscript
# 62: no in-image titles/subtitles (text moves to captions) plus small layout fixes over 59_fig4_redetection_v2.R; no number changes.
# 59: layout fixes over 46_fig4_redetection.R (no number changes); see notes/25.
# Figure 4 (ggplot2 version of scripts/39): real re-detection curve, fixed-pool vs growing-pool fits.
#   Rscript scripts/62_fig4_redetection_v3.R [project_root]
# No asymptote is drawn. n = 96 diverse panel (open symbol) and the full 933-genome screen (diamond)
# are excluded from the fits. Pearson chi-square recomputed from the tables and checked against notes/22.
# The growing-pool curve is evaluated by scripts/43 (from scripts/27); the fixed-pool curve is drawn as
# straight segments through its stored predictions (its fit is degenerate: K ~ 1e11, alpha ~ 0).
suppressMessages({library(ggplot2); library(dplyr); library(patchwork)})
args <- commandArgs(TRUE)
proj <- if (length(args) >= 1) args[1] else normalizePath(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
setwd(proj); Tb <- "results/tables"
sub <- read.csv(file.path(Tb, "recomb_subsample_screen.csv"))
gp  <- read.csv(file.path(Tb, "growing_pool_real_curve.csv"))
fx  <- read.csv(file.path(Tb, "detection_correction_real_curve.csv"))
gc  <- read.csv(file.path(Tb, "fig4_growing_curve.csv"))
sat <- read.csv(file.path(Tb, "recomb_saturation_fits.csv"))
stopifnot(all(sub$status == "ok"))
col <- c(signature_exact = "signature_exact", bp_bin_50nt = "strain_pair_bp")
nice <- c(signature_exact = "event = exact signature", bp_bin_50nt = "event = 50-nt breakpoint class")
full_obs <- c(signature_exact = sat$observed_max[sat$curve == "re-detection" & sat$criterion == "signature_exact"],
              bp_bin_50nt = sat$observed_max[sat$curve == "re-detection" & sat$criterion == "strain_pair_bp"])
stopifnot(full_obs[["signature_exact"]] == 66, full_obs[["bp_bin_50nt"]] == 50)
panel <- function(crit) {
  v <- col[[crit]]
  rs <- sub |> filter(n != 96) |> mutate(y = .data[[v]])
  sm <- rs |> group_by(n) |> summarise(m = mean(triplets_used), mean = mean(y), sd = sd(y), .groups = "drop")
  d96 <- sub |> filter(n == 96) |> mutate(y = .data[[v]])
  G <- gp |> filter(criterion == crit, !is.na(observed_mean), observed_mean != "")
  F <- fx |> filter(criterion == crit)
  chi <- function(o, p) sum((o - p)^2 / p)
  cg <- chi(as.numeric(G$observed_mean), G$predicted); cf <- chi(F$observed_mean, F$predicted)
  stopifnot(abs(cg - c(signature_exact = 1.18, bp_bin_50nt = 0.88)[[crit]]) < 0.01)
  lab_f <- sprintf("fixed pool (chi^2 = %.2f)", cf)
  lab_g <- sprintf("growing pool, K(m) = kappa*H_m (chi^2 = %.2f)", cg)
  lab_expr <- c(as.expression(bquote(fixed~pool~(chi^2 == .(sprintf("%.2f", cf))))), as.expression(bquote(growing~pool*","~K(m) == kappa*H[m]~(chi^2 == .(sprintf("%.2f", cg))))))
  ggplot() +
    geom_point(data = rs, aes(triplets_used, y), colour = "#222222", alpha = .18, size = .5) +
    geom_line(data = F, aes(m_mean, predicted, colour = lab_f, linetype = lab_f), linewidth = .55) +
    geom_line(data = gc |> filter(criterion == crit), aes(m, mu, colour = lab_g, linetype = lab_g), linewidth = .65) +
    geom_errorbar(data = sm, aes(m, ymin = mean - sd, ymax = mean + sd), width = .04, linewidth = .3) +
    geom_point(data = sm, aes(m, mean, shape = "mean +/- SD of 20 random draws"), size = 1.6, colour = "#222222") +
    geom_point(data = d96, aes(triplets_used, y, shape = "n = 96 farthest-point panel (not in fits)"), size = 2.1, stroke = .6, fill = "white", colour = "#222222") +
    geom_point(aes(933, full_obs[[crit]], shape = "full screen, n = 933 (not in fits)"), size = 2, colour = "#222222") +
    scale_colour_manual(values = setNames(c("#D55E00", "#009E73"), c(lab_f, lab_g)), breaks = c(lab_f, lab_g), labels = lab_expr, name = NULL) +
    scale_linetype_manual(values = setNames(c("dashed", "solid"), c(lab_f, lab_g)), breaks = c(lab_f, lab_g), labels = lab_expr, name = NULL) +
    scale_shape_manual(values = c("mean +/- SD of 20 random draws" = 16, "n = 96 farthest-point panel (not in fits)" = 21,
                                  "full screen, n = 933 (not in fits)" = 18), name = NULL) +
    scale_x_log10(breaks = c(50, 100, 200, 400, 700), limits = c(38, 1150)) +
    scale_y_continuous(limits = c(0, max(80, max(rs$y) * 1.15)), expand = c(0, 0)) +
    labs(x = "children flagged by the screen, m", y = if (crit == "signature_exact") "distinct events detected" else NULL,
         subtitle = NULL) +
    guides(colour = guide_legend(order = 1), linetype = guide_legend(order = 1), shape = guide_legend(order = 2)) +
    theme_classic(base_size = 7) + theme(axis.text = element_text(colour = "black"), legend.position = c(0.02, 0.98),
          legend.justification = c(0, 1), legend.key.height = unit(0.32, "cm"), legend.text = element_text(size = 6),
          legend.background = element_blank(), plot.subtitle = element_text(size = 7.5))
}
fig <- panel("signature_exact") + panel("bp_bin_50nt") + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 10))
ggsave("results/figures/fig4R3_redetection.png", fig, width = 7.2, height = 3.3, dpi = 400, bg = "white")
ggsave("results/figures/fig4R3_redetection.pdf", fig, width = 7.2, height = 3.3, bg = "white")
cat("ok\n")
