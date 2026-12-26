#!/usr/bin/env Rscript
# 83: the reporting ceiling. What limits a screen's event count, the sample or
# the one-row-per-sequence output convention?
#   Rscript scripts/83_fig_reporting_ceiling.R [project_root]
# Inputs  results/tables/reporting_ceiling_{n933,small}.csv  (scripts/82)
# Outputs results/figures/fig8_reporting_ceiling.{png,pdf}
#         results/tables/reporting_ceiling_summary.csv
# No in-image titles. Panel letters lowercase bold, added by patchwork.
suppressMessages({library(ggplot2); library(dplyr); library(tidyr); library(patchwork)})
args <- commandArgs(TRUE)
proj <- if (length(args) >= 1) args[1] else normalizePath(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
setwd(proj); Tb <- "results/tables"

big <- read.csv(file.path(Tb, "reporting_ceiling_n933.csv"))
sml <- read.csv(file.path(Tb, "reporting_ceiling_small.csv"))
d <- bind_rows(big, sml)

# The recomputed ARG must reproduce the recorded truth exactly, or the rest is
# describing a different simulation than the one 3SEQ was run on.
stopifnot(all(d$true_topology_changes_recorded == d$true_topology_changes_recomputed))
stopifnot(all(d$events_with_moved_samples == d$true_topology_changes_recorded))
stopifnot(all(d$ceiling_one_per_sequence <= pmin(d$n, d$true_topology_changes_recorded)))

d <- d |> mutate(K = true_topology_changes_recorded,
                 ceiling = ceiling_one_per_sequence,
                 random = random_reporting_mean,
                 obs = as.numeric(detected_bp_exact),
                 n_lab = factor(n, sort(unique(n)), paste0("n = ", sort(unique(n)))))

SER <- c(ceiling = "best case, one event per sequence",
         random  = "one event per sequence, chosen at random",
         obs     = "3SEQ, distinct signatures")
COL <- c(ceiling = "#0072B2", random = "#E69F00", obs = "#999999")
SHP <- c(ceiling = 17, random = 15, obs = 16)

long <- d |> select(n, n_lab, K, all_of(names(SER))) |>
  pivot_longer(all_of(names(SER)), names_to = "series", values_to = "val") |>
  mutate(series = factor(series, names(SER)), frac = val / K)

th <- theme_classic(base_size = 7) +
  theme(axis.text = element_text(colour = "black"), strip.background = element_blank(),
        legend.position = "bottom", legend.key.height = unit(7, "pt"))
sc <- list(scale_colour_manual(values = COL, labels = SER, name = NULL),
           scale_shape_manual(values = SHP, labels = SER, name = NULL))

pa <- ggplot(long, aes(K, val, colour = series, shape = series)) +
  geom_abline(colour = "#555555", linewidth = .3) +
  geom_point(size = 1.3, alpha = .85, na.rm = TRUE) +
  facet_wrap(~n_lab, nrow = 1) + sc +
  scale_x_log10() + scale_y_log10() +
  labs(x = NULL, y = "events reported") + th

pb <- ggplot(long, aes(K, frac, colour = series, shape = series)) +
  geom_hline(yintercept = 1, colour = "#555555", linewidth = .3) +
  geom_point(size = 1.3, alpha = .85, na.rm = TRUE) +
  facet_wrap(~n_lab, nrow = 1) + sc +
  scale_x_log10() + scale_y_continuous(limits = c(0, NA)) +
  labs(x = "true topology-changing events in the sample's ancestry, K",
       y = "reported / K") + th + theme(strip.text = element_blank())

fig <- pa / pb + plot_layout(guides = "collect", heights = c(1, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 10), legend.position = "bottom")

dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
ggsave("results/figures/fig8_reporting_ceiling.png", fig, width = 7.2, height = 4.6, dpi = 400, bg = "white")
ggsave("results/figures/fig8_reporting_ceiling.pdf", fig, width = 7.2, height = 4.6, bg = "white")

summ <- d |> group_by(n, rho_per_site) |>
  summarise(replicates = n(), K_mean = mean(K),
            ceiling_mean = mean(ceiling), ceiling_over_K = mean(ceiling / K),
            random_over_K = mean(random / K), obs_over_K = mean(obs / K, na.rm = TRUE),
            ceiling_binds = sum(ceiling < K), .groups = "drop") |>
  mutate(across(c(K_mean, ceiling_mean, ceiling_over_K, random_over_K, obs_over_K),
                \(x) round(x, 3)))
write.csv(summ, file.path(Tb, "reporting_ceiling_summary.csv"), row.names = FALSE)
print(as.data.frame(summ), row.names = FALSE)
cat("ok\n")
