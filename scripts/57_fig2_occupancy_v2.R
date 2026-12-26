#!/usr/bin/env Rscript
# 57: layout fixes over 44_fig2_occupancy.R (no number changes); see notes/25.
# Figure 2 (ggplot2 version of scripts/37): the occupancy model against known truth.
#   Rscript scripts/57_fig2_occupancy_v2.R [project_root] [criterion]
# Plot only; the model curves and held-out predictions are tables written by scripts/43
# from scripts/27's own functions. Checks: replicate counts and the stored held-out RMSE.
suppressMessages({library(ggplot2); library(dplyr); library(patchwork)})
args <- commandArgs(TRUE)
proj <- if (length(args) >= 1) args[1] else normalizePath(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
crit <- if (length(args) >= 2) args[2] else "signature_exact"
stopifnot(crit %in% c("signature_exact", "bp_bin_50nt")); setwd(proj)
Tb <- "results/tables"
pts <- read.csv(file.path(Tb, "fig2_points.csv")) |> filter(criterion == crit)
cur <- read.csv(file.path(Tb, "fig2_curves.csv")) |> filter(criterion == crit)
hp  <- read.csv(file.path(Tb, "fig2_heldout_pred.csv")) |> filter(criterion == crit)
held <- read.csv(file.path(Tb, "detection_correction_heldout.csv")) |> filter(criterion == crit)
fits <- read.csv(file.path(Tb, "detection_correction_fits.csv")) |> filter(criterion == crit)
stopifnot(nrow(pts) == fits$n_replicates[1], sum(pts$n == 300) == 40)
ORDER <- c("linear", "power", "uniform", "dirichlet", "dirichlet_fp")
LAB <- c(linear = "linear (no loss)", power = "power law", uniform = "occupancy, even clades",
         dirichlet = "occupancy, Dirichlet clades", dirichlet_fp = if (crit == "signature_exact") "Dirichlet + spurious signatures" else "Dirichlet + spurious classes")
COL <- c(linear = "#E69F00", power = "#CC79A7", uniform = "#56B4E9", dirichlet = "#009E73", dirichlet_fp = "#D55E00")
LTY <- c(linear = "dotted", power = "dotdash", uniform = "dashed", dirichlet = "solid", dirichlet_fp = "solid")
LWD <- c(linear = .5, power = .5, uniform = .5, dirichlet = .55, dirichlet_fp = .85)
cur$model <- factor(cur$model, ORDER); hp$model <- factor(hp$model, ORDER)
lab_n <- cur |> distinct(n, m_median) |> arrange(n) |> mutate(lab = factor(sprintf("n = %d genomes\n(median m = %d flagged)", n, round(m_median)), levels = sprintf("n = %d genomes\n(median m = %d flagged)", n, round(m_median))))
cur <- left_join(cur, lab_n, by = c("n", "m_median")); pts <- left_join(pts, lab_n |> select(n, lab), by = "n")
ylab <- if (crit == "signature_exact") "distinct signatures detected" else "distinct 50-nt breakpoint classes detected"
th <- theme_classic(base_size = 7) + theme(axis.text = element_text(colour = "black"),
        strip.background = element_blank(), strip.text = element_text(size = 6.5), legend.position = "bottom",
        legend.key.width = unit(0.9, "cm"))
zero <- pts |> filter(D == 0) |> mutate(D = 0.85)
pts <- pts |> filter(D > 0)
pa <- ggplot() +
  geom_point(data = pts, aes(K, D), size = 0.7, alpha = .65, colour = "#333333") +
  geom_point(data = zero, aes(K, D), shape = 6, size = 0.9, colour = "#333333", stroke = 0.3) +
  geom_line(data = cur, aes(K, mu, colour = model, linetype = model, linewidth = model)) +
  facet_wrap(~lab, nrow = 1) +
  scale_x_log10(limits = c(0.8, 1000), breaks = c(1, 10, 100, 1000)) +
  scale_y_log10(limits = c(0.8, 300), breaks = c(1, 10, 100)) +
  scale_colour_manual(values = COL, labels = LAB, name = NULL) +
  scale_linetype_manual(values = LTY, labels = LAB, name = NULL) +
  scale_linewidth_manual(values = LWD, labels = LAB, name = NULL) +
  labs(x = "true topology changes, K", y = ylab, caption = "open triangles at the axis floor: no event detected (D = 0)") + th + theme(plot.caption = element_text(size = 5.5, hjust = 0))
lim <- max(hp$observed) * 1.15
pb <- ggplot(hp, aes(observed, predicted, colour = model)) +
  geom_abline(colour = "#777777", linewidth = .3) + geom_point(size = 0.8, alpha = .8) +
  coord_equal(xlim = c(0, lim), ylim = c(0, lim)) +
  scale_colour_manual(values = COL, labels = LAB, name = NULL, guide = "none") +
  labs(x = if (crit == "signature_exact") "observed distinct signatures (n = 300)" else "observed distinct 50-nt classes (n = 300)", y = "predicted from n <= 200 fit") + th
# check against stored held-out table
for (m in ORDER) { s <- hp[hp$model == m, ]; r <- held[held$model == m, ]
  stopifnot(abs(sqrt(mean((s$observed - s$predicted)^2)) - r$rmse) < 0.1) }
eb <- held |> mutate(model = factor(model, rev(ORDER)),
                     txt = sprintf("%.0f%%   RMSE %.1f, bias %+.1f", 100 * mean_abs_rel_err, rmse, bias))
pc <- ggplot(eb, aes(mean_abs_rel_err, model, fill = model)) + geom_col(width = .62) +
  geom_text(aes(label = txt), hjust = -0.05, size = 2.1) +
  scale_fill_manual(values = COL, guide = "none") + scale_y_discrete(labels = LAB) +
  scale_x_continuous(limits = c(0, max(eb$mean_abs_rel_err) * 2.6), expand = c(0, 0)) +
  labs(x = "mean absolute relative error, held-out n = 300", y = NULL) + th
fig <- pa / (pb + pc + plot_layout(widths = c(1, 1.35))) + plot_layout(heights = c(1, 1.05), guides = "collect") +
  plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 10), legend.position = "bottom")
out <- sprintf("results/figures/fig2R2_occupancy_%s", crit)
ggsave(paste0(out, ".png"), fig, width = 7.2, height = 5.6, dpi = 400, bg = "white")
ggsave(paste0(out, ".pdf"), fig, width = 7.2, height = 5.6, bg = "white")
cat("ok; ggplot2", as.character(packageVersion("ggplot2")), "\n")
