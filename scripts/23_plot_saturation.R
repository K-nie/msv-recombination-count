#!/usr/bin/env Rscript
# Saturation of the detected recombination event count with sampling effort.
#
#   Rscript scripts/23_plot_saturation.R
#
# Reads
#   results/tables/recomb_subsample_screen.csv      re-detection, script 21
#   results/tables/recomb_rarefaction_fixed.csv     fixed detection, script 20
#   results/tables/recomb_sim_truth.csv             simulation, script 22
#   results/tables/recomb_chao2.csv                 Chao2, script 25 (optional)
# Writes
#   results/figures/recomb_saturation.pdf / .png
#   results/tables/recomb_saturation_fits.csv
#
# The asymptote of each curve is estimated with asymptotic regression
# (stats::nls with the self-starting SSasymp model), which is the standard
# parametric fit for a saturating accumulation curve and ships with base R.
# The incidence-based nonparametric estimator (Chao2) is computed separately
# by scripts/25_chao2_asymptote.R with vegan::specpool, and is read back in
# here and drawn on panel a as a dotted reference line with a +/- 1 SE band,
# so the parametric and nonparametric answers sit on the same axes.
#
# Figure conventions follow the project default: no title drawn on the figure,
# lowercase bold panel letters, sans-serif in-figure text, double-column
# width, colourblind-safe palette.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(patchwork)
})

# Run from the project root; both paths are relative to it.
root <- "."
if (!dir.exists(file.path(root, "results"))) {
  stop("run this from the project root: results/ not found")
}
tab <- function(...) file.path(root, "results", "tables", ...)
fig <- function(...) file.path(root, "results", "figures", ...)

CRIT_LEVELS <- c("strain_pair", "strain_pair_bp", "signature_exact")
CRIT_LABELS <- c(strain_pair = "parental strain pair",
                 strain_pair_bp = "strain pair + 50 nt breakpoint bin",
                 signature_exact = "strain pair + exact breakpoints")
# Okabe-Ito, colourblind-safe
PAL <- c("parental strain pair" = "#0072B2",
         "strain pair + 50 nt breakpoint bin" = "#D55E00",
         "strain pair + exact breakpoints" = "#009E73")

base_theme <- theme_classic(base_size = 8, base_family = "Helvetica") +
  theme(
    legend.position = "top",
    legend.title = element_blank(),
    legend.key.size = unit(3, "mm"),
    legend.margin = margin(0, 0, 0, 0),
    axis.line = element_line(linewidth = 0.3),
    axis.ticks = element_line(linewidth = 0.3),
    plot.tag = element_text(size = 9, face = "bold")
  )

# ---------------------------------------------------------------- re-detection
screen <- read.csv(tab("recomb_subsample_screen.csv"), stringsAsFactors = FALSE)
screen <- screen[screen$status == "ok", ]
random_runs <- screen[!grepl("^farthest", screen$tag), ]

long <- random_runs |>
  select(n, all_of(CRIT_LEVELS)) |>
  pivot_longer(-n, names_to = "criterion", values_to = "events")

summ <- long |>
  group_by(criterion, n) |>
  summarise(reps = dplyr::n(),
            mean = mean(events), sd = sd(events),
            lo = quantile(events, 0.025), hi = quantile(events, 0.975),
            .groups = "drop") |>
  mutate(label = factor(CRIT_LABELS[criterion], levels = CRIT_LABELS))

# the full-scale run from notes/16, as the n = 933 endpoint
full_pt <- data.frame(
  criterion = CRIT_LEVELS,
  n = 933,
  mean = c(17, 50, 66)
) |> mutate(label = factor(CRIT_LABELS[criterion], levels = CRIT_LABELS))

farthest <- screen[grepl("^farthest", screen$tag), ]
farthest_pt <- if (nrow(farthest)) {
  data.frame(criterion = CRIT_LEVELS, n = farthest$n[1],
             mean = as.numeric(farthest[1, CRIT_LEVELS])) |>
    mutate(label = factor(CRIT_LABELS[criterion], levels = CRIT_LABELS))
} else NULL

# Chao2 from script 25, drawn as a horizontal reference: the nonparametric
# estimate of how many distinct events the 933-genome output implies exist.
chao_path <- tab("recomb_chao2.csv")
chao <- NULL
if (file.exists(chao_path)) {
  ch <- read.csv(chao_path, stringsAsFactors = FALSE)
  ch <- ch[grepl("^fixed detection", ch$scope), ]
  if (nrow(ch)) {
    chao <- data.frame(criterion = ch$criterion, chao2 = ch$chao2,
                       lo = ch$chao2 - ch$chao2_se, hi = ch$chao2 + ch$chao2_se)
    chao$label <- factor(CRIT_LABELS[chao$criterion], levels = CRIT_LABELS)
  }
}

pa <- ggplot(summ, aes(n, mean, colour = label, fill = label)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, colour = NA) +
  geom_line(linewidth = 0.5) +
  geom_point(size = 0.9) +
  geom_point(data = full_pt, shape = 18, size = 2.2, show.legend = FALSE) +
  scale_colour_manual(values = PAL) +
  scale_fill_manual(values = PAL, guide = "none") +
  labs(x = "genomes screened", y = "distinct events detected") +
  base_theme
if (!is.null(chao)) {
  pa <- pa +
    geom_rect(data = chao,
              aes(xmin = -Inf, xmax = Inf, ymin = lo, ymax = hi, fill = label),
              inherit.aes = FALSE, alpha = 0.10, show.legend = FALSE) +
    geom_hline(data = chao, aes(yintercept = chao2, colour = label),
               linetype = 3, linewidth = 0.4, show.legend = FALSE)
}
if (!is.null(farthest_pt)) {
  pa <- pa + geom_point(data = farthest_pt, shape = 1, size = 2.2,
                        stroke = 0.5, show.legend = FALSE)
}

# ------------------------------------------------------------ fixed detection
rare <- read.csv(tab("recomb_rarefaction_fixed.csv"), stringsAsFactors = FALSE) |>
  mutate(label = factor(CRIT_LABELS[criterion], levels = CRIT_LABELS))

pb <- ggplot(rare, aes(n_children, mean, colour = label, fill = label)) +
  geom_ribbon(aes(ymin = q025, ymax = q975), alpha = 0.18, colour = NA,
              show.legend = FALSE) +
  geom_line(linewidth = 0.5, show.legend = FALSE) +
  scale_colour_manual(values = PAL) +
  scale_fill_manual(values = PAL, guide = "none") +
  labs(x = "recipient genomes drawn from the 933-genome output",
       y = "distinct events detected") +
  base_theme + theme(legend.position = "none")

# ------------------------------------------------------------------ simulation
sim_path <- tab("recomb_sim_truth.csv")
have_sim <- file.exists(sim_path)
if (have_sim) {
  sim <- read.csv(sim_path, stringsAsFactors = FALSE)
  # Replicates whose p-values were approximated are not exact and so are not
  # comparable with the real screen, which had none.
  n_approx <- sum(sim$pvals_approximated != 0)
  if (n_approx > 0) {
    message(sprintf("dropping %d simulated replicates with approximated p-values",
                    n_approx))
    sim <- sim[sim$pvals_approximated == 0, ]
  }
  sim$rho_lab <- factor(sprintf("%.0e", sim$rho_per_site),
                        levels = sprintf("%.0e", sort(unique(sim$rho_per_site))))
  sim$efficiency <- ifelse(sim$true_topology_changes > 0,
                           sim$detected_bp_bin / sim$true_topology_changes, NA)

  # Log axes: the interesting behaviour spans two orders of magnitude in true
  # event count, and the over-counting at low density is invisible on a linear
  # scale next to the under-counting at high density.
  pc <- ggplot(sim[sim$true_topology_changes > 0 & sim$detected_bp_bin > 0, ],
               aes(true_topology_changes, detected_bp_bin,
                   colour = rho_lab, shape = factor(n))) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, linewidth = 0.3,
                colour = "grey40") +
    geom_point(size = 1, alpha = 0.85) +
    scale_x_log10() + scale_y_log10() +
    scale_colour_viridis_d(option = "C", end = 0.85,
                           name = "recombination rate\n(per site)") +
    scale_shape_manual(values = c(16, 17, 15, 3), name = "genomes") +
    labs(x = "true topology-changing recombinations in the ARG",
         y = "distinct events detected (50 nt bin)") +
    base_theme + theme(legend.position = "right",
                       legend.title = element_text(size = 7))

  sim_summ <- sim |>
    filter(true_topology_changes > 0) |>
    group_by(rho_lab, n) |>
    summarise(eff = mean(efficiency),
              eff_lo = quantile(efficiency, 0.025),
              eff_hi = quantile(efficiency, 0.975),
              truth = mean(true_topology_changes), .groups = "drop")

  pd <- ggplot(sim_summ, aes(n, eff, colour = rho_lab, fill = rho_lab)) +
    geom_hline(yintercept = 1, linetype = 2, linewidth = 0.3, colour = "grey40") +
    geom_ribbon(aes(ymin = eff_lo, ymax = eff_hi), alpha = 0.15, colour = NA) +
    geom_line(linewidth = 0.5) + geom_point(size = 0.9) +
    scale_colour_viridis_d(option = "C", end = 0.85, guide = "none") +
    scale_fill_viridis_d(option = "C", end = 0.85, guide = "none") +
    scale_y_log10() +
    labs(x = "genomes screened",
         y = "detected / true (50 nt bin)") +
    base_theme + theme(legend.position = "none")
} else {
  message("simulation table absent; drawing panels a and b only")
}

# ------------------------------------------------------------- asymptotic fits
fit_rows <- list()
fit_one <- function(df, curve, crit) {
  df <- df[order(df$x), ]
  out <- data.frame(curve = curve, criterion = crit,
                    asymptote = NA_real_, asymptote_se = NA_real_,
                    observed_max = max(df$y), converged = FALSE)
  f <- try(nls(y ~ SSasymp(x, Asym, R0, lrc), data = df), silent = TRUE)
  if (!inherits(f, "try-error")) {
    co <- summary(f)$coefficients
    out$asymptote <- co["Asym", 1]
    out$asymptote_se <- co["Asym", 2]
    out$converged <- TRUE
  }
  out
}
for (crit in CRIT_LEVELS) {
  d <- summ[summ$criterion == crit, ]
  d2 <- rbind(data.frame(x = d$n, y = d$mean),
              data.frame(x = 933, y = full_pt$mean[full_pt$criterion == crit]))
  fit_rows[[length(fit_rows) + 1]] <- fit_one(d2, "re-detection", crit)
  r <- rare[rare$criterion == crit, ]
  fit_rows[[length(fit_rows) + 1]] <-
    fit_one(data.frame(x = r$n_children, y = r$mean), "fixed-detection", crit)
}
fits <- do.call(rbind, fit_rows)
write.csv(fits, tab("recomb_saturation_fits.csv"), row.names = FALSE)
print(fits)

# ----------------------------------------------------------------- assemble
if (have_sim) {
  design <- (pa | pb) / (pc | pd)
} else {
  design <- (pa | pb)
}
design <- design +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 9, face = "bold"),
        legend.position = "bottom", legend.box = "vertical")

dir.create(fig(), showWarnings = FALSE, recursive = TRUE)
h <- if (have_sim) 140 else 75
# cairo_pdf is not available in this R build (the X11 / cairo shared objects
# are missing), so the vector output goes through the base pdf device. Only
# Helvetica is used in the figure, which that device has.
ggsave(fig("recomb_saturation.pdf"), design,
       width = 183, height = h, units = "mm", device = "pdf")
ggsave(fig("recomb_saturation.png"), design,
       width = 183, height = h, units = "mm", dpi = 300)
cat("wrote", fig("recomb_saturation.pdf"), "and .png\n")
