#!/usr/bin/env Rscript
# 67: no in-image titles/subtitles (text moves to captions) plus small layout fixes over 58_fig3_validation_v2.R; no number changes.
# 58: layout fixes over 45_fig3_validation.R (no number changes); see notes/25.
# Figure 3 (ggplot2 version of scripts/38): validation on fresh simulated screens.
#   Rscript scripts/67_fig3_validation_v3.R [project_root]
# Chao1 values are taken from the stored table (verified against vegan::estimateR, notes in
# figures/tool_audit); nothing is re-estimated here.
suppressMessages({library(ggplot2); library(dplyr); library(tidyr); library(patchwork)})
args <- commandArgs(TRUE)
proj <- if (length(args) >= 1) args[1] else normalizePath(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
setwd(proj); Tb <- "results/tables"
est <- read.csv(file.path(Tb, "detection_validation_estimators.csv"))
fp  <- read.csv(file.path(Tb, "detection_validation_estimators_fp.csv"))
man <- read.csv(file.path(Tb, "detection_validation_n100.csv"))
key <- c("n", "rho_per_site", "replicate", "criterion")
d <- est |> left_join(fp |> transmute(across(all_of(key)), model_fp = suppressWarnings(as.numeric(model))), by = key)
stopifnot(nrow(d) == 30, all(table(d$criterion) == 15))
m <- man |> select(rho_per_site, replicate, K_m = true_topology_changes, bin = detected_bp_bin, ex = detected_bp_exact)
d <- d |> left_join(m, by = c("rho_per_site", "replicate"))
stopifnot(all(d$true_topology_changes == d$K_m),
          all(d$observed == ifelse(d$criterion == "signature_exact", d$ex, d$bin)))
SER <- c(observed = "raw distinct count", chao1 = "Chao1", model = "occupancy inversion (Dirichlet)",
         model_fp = "inversion + spurious term")
COL <- c(observed = "#999999", chao1 = "#E69F00", model = "#009E73", model_fp = "#D55E00")
SHP <- c(observed = 16, chao1 = 15, model = 17, model_fp = 18)
long <- d |> select(criterion, K = true_topology_changes, all_of(names(SER))) |>
  pivot_longer(all_of(names(SER)), names_to = "series", values_to = "est") |>
  mutate(series = factor(series, names(SER)), ratio = est / K,
         crit = factor(criterion, c("signature_exact", "bp_bin_50nt"),
                       c("event = exact signature", "event = 50-nt breakpoint class")))
nosol <- long |> filter(is.na(est))
th <- theme_classic(base_size = 7) + theme(axis.text = element_text(colour = "black"),
        strip.background = element_blank(), legend.position = "bottom")
sc <- list(scale_colour_manual(values = COL, labels = SER, name = NULL),
           scale_shape_manual(values = SHP, labels = SER, name = NULL))
pa <- ggplot(long, aes(K, est, colour = series, shape = series)) +
  geom_abline(colour = "#555555", linewidth = .3) + geom_point(size = 1.4, alpha = .85, na.rm = TRUE) +
  geom_point(data = nosol, aes(K, 3), shape = 4, size = 2.8, stroke = .7, show.legend = FALSE) +
  facet_wrap(~crit) + sc +
  scale_x_log10(limits = c(5, 250), breaks = c(10, 100)) + scale_y_log10(limits = c(2.6, 600), breaks = c(10, 100)) +
  labs(x = NULL, y = "estimated number of events") + th
pb <- ggplot(long, aes(K, ratio, colour = series, shape = series)) +
  geom_hline(yintercept = 1, colour = "#555555", linewidth = .3) + geom_vline(xintercept = 10, colour = "#999999", linetype = "dotted", linewidth = .3) +
  geom_point(size = 1.4, alpha = .85, na.rm = TRUE) +
  geom_point(data = nosol, aes(K, 0.075), shape = 4, size = 2.8, stroke = .7, show.legend = FALSE) +
  geom_text(data = data.frame(crit = factor(levels(long$crit)[1], levels(long$crit)), x = 11, y = 0.075), aes(x, y, label = "X = inversion has no solution"), hjust = 0, size = 2.1, colour = "#D55E00", inherit.aes = FALSE) +
  facet_wrap(~crit) + sc +
  scale_x_log10(limits = c(5, 250), breaks = c(10, 100)) +
  scale_y_log10(limits = c(0.06, 14), breaks = c(.1, .25, .5, 1, 2, 4, 8), labels = c("0.1", "0.25", "0.5", "1", "2", "4", "8")) +
  labs(x = "true topology changes, K", y = "estimate / K") + th + theme(strip.text = element_blank())
fig <- pa / pb + plot_layout(guides = "collect", heights = c(1.15, 1)) + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 10), legend.position = "bottom")
ggsave("results/figures/fig3R3_validation.png", fig, width = 7.2, height = 5.6, dpi = 400, bg = "white")
ggsave("results/figures/fig3R3_validation.pdf", fig, width = 7.2, height = 5.6, bg = "white")
cat("ok\n")
