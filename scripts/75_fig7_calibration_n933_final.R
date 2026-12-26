#!/usr/bin/env Rscript
# The figure the corrected count needs: detected signatures against recorded
# events at the real sample size, with the real screen placed on the curve and
# the gap in the simulated levels left visible.
#
#   Rscript 75_fig7_calibration_n933_final.R <criterion> <out_stem>
#
# Tables from 70_fig_calibration_n933_tables.py.
# Final version of 71/71b. PDFs use ggsave's default pdf() device, as scripts 60-67 do:
# cairo_pdf needs XQuartz, which this machine does not have.
suppressPackageStartupMessages({library(ggplot2); library(patchwork); library(scales)})

args <- commandArgs(trailingOnly = TRUE)
crit <- if (length(args) >= 1) args[1] else "signature_exact"
stem <- if (length(args) >= 2) args[2] else "figures/fig_calib933/fig_calib933_signature_exact"
base <- "results/tables/fig_calib933"

pts  <- read.csv(paste0(base, "_points.csv"))
cur  <- subset(read.csv(paste0(base, "_curve.csv")), criterion == crit)
real <- subset(read.csv(paste0(base, "_real.csv")),  criterion == crit)
pts$D <- pts[[crit]]
pts   <- subset(pts, K > 0)
pts$tier <- factor(signif(pts$rho, 2))

# the interval comes from the inversion table, not recomputed here
ci <- if (crit == "signature_exact") c(80.9, 140.9) else c(65.6, 133.6)

lab <- if (crit == "signature_exact") "distinct exact signatures" else "distinct 50-nt breakpoint classes"

# the unoccupied span of simulated detected counts that contains the real one
below <- max(pts$D[pts$D < real$D_obs]); above <- min(pts$D[pts$D > real$D_obs])

pal <- c("#2B6CB0", "#2F855A", "#B7791F", "#C05621", "#9B2C2C")

p1 <- ggplot() +
  annotate("rect", xmin = 1, xmax = Inf, ymin = below, ymax = above,
           fill = "grey88", alpha = 0.7) +
  geom_ribbon(data = cur, aes(K, ymin = pmax(lo, 0.5), ymax = hi),
              fill = "grey60", alpha = 0.35) +
  geom_line(data = cur, aes(K, mu), linewidth = 0.6) +
  geom_point(data = pts, aes(K, pmax(D, 0.5), colour = tier),
             size = 1.9, alpha = 0.9) +
  geom_hline(yintercept = real$D_obs, linetype = "22", linewidth = 0.4) +
  annotate("segment", x = ci[1], xend = ci[2], y = real$D_obs, yend = real$D_obs,
           linewidth = 1.4, colour = "black") +
  annotate("point", x = real$K_hat, y = real$D_obs, shape = 23, size = 3,
           fill = "white", stroke = 0.9) +
  annotate("text", x = real$K_hat, y = real$D_obs, label = "MSV, 933 genomes",
           hjust = 1.1, vjust = -1.1, size = 2.9) +
  scale_colour_manual(values = pal, name = expression(rho~"(per site)")) +
  scale_x_log10(breaks = c(1, 3, 10, 30, 100, 300, 1000),
                labels = label_number(accuracy = 1)) +
  scale_y_log10(breaks = c(1, 3, 10, 30, 100, 300),
                labels = label_number(accuracy = 1)) +
  labs(x = "recombination events recorded in the simulation (K)",
       y = paste("detected", lab),
       tag = "a") +
  theme_classic(base_size = 9) +
  guides(colour = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(legend.position = "bottom",
        legend.text = element_text(size = 7.5),
        legend.margin = margin(t = -4),
        legend.background = element_blank(),
        legend.key.height = unit(8, "pt"),
        plot.tag = element_text(face = "bold"))

p2 <- ggplot(pts, aes(x = pmax(D, 0.5), y = 0)) +
  annotate("rect", xmin = below, xmax = above, ymin = -1, ymax = 1,
           fill = "grey88", alpha = 0.9) +
  geom_point(aes(colour = tier), position = position_jitter(height = 0.35, seed = 1),
             size = 1.8, alpha = 0.9, show.legend = FALSE) +
  geom_vline(xintercept = real$D_obs, linewidth = 0.5) +
  annotate("text", x = real$D_obs, y = 0.85,
           label = paste0("observed, ", real$D_obs), hjust = -0.1, size = 2.9) +
  annotate("text", x = below * 0.92, y = -0.55, hjust = 1,
           label = paste0("no simulated screen between ", below, " and ", above),
           size = 2.7, colour = "grey25") +
  scale_colour_manual(values = pal) +
  scale_x_log10(breaks = c(1, 3, 10, 30, 100, 300),
                labels = label_number(accuracy = 1)) +
  scale_y_continuous(limits = c(-1, 1), breaks = NULL) +
  labs(x = paste0(lab, " detected in the 40 simulated screens at n = 933"),
       y = NULL, tag = "b") +
  theme_classic(base_size = 9) +
  theme(axis.line.y = element_blank(), axis.ticks.y = element_blank(),
        axis.title.x = element_text(hjust = 1),  # right-aligned: centred, the long title overruns the figure edge
        plot.tag = element_text(face = "bold"))

sens <- read.csv(paste0(base, "_sens.csv"))
sens$label <- factor(sens$label, levels = rev(sens$label))
sens$group <- factor(sens$group,
  levels = c("reference", "tier", "local", "resample", "alpha"),
  labels = c("all replicates", "one rate tier dropped", "replicates near D",
             "resampled replicates", "share evenness fixed"))
p3 <- ggplot(sens, aes(K, label, colour = group)) +
  annotate("rect", xmin = ci[1], xmax = ci[2], ymin = -Inf, ymax = Inf,
           fill = "grey90") +
  geom_vline(xintercept = real$K_hat, linetype = "22", linewidth = 0.4) +
  geom_segment(aes(x = lo, xend = hi, y = label, yend = label), na.rm = TRUE,
               linewidth = 0.5) +
  geom_point(size = 1.9) +
  scale_colour_manual(values = c("black", "#2B6CB0", "#2F855A", "#B7791F", "#9B2C2C"),
                      name = NULL) +
  scale_x_continuous(limits = c(74, 148)) +
  labs(x = "corrected event count K at D = 65, m = 933", y = NULL, tag = "c") +
  theme_classic(base_size = 9) +
  theme(legend.position = "none", plot.tag = element_text(face = "bold"),
        axis.text.y = element_text(size = 7.5))

g <- if (crit == "signature_exact") p1 / p2 / p3 + plot_layout(heights = c(3, 0.9, 2.4)) else p1 / p2 + plot_layout(heights = c(3, 1))
h <- if (crit == "signature_exact") 8.4 else 6.0
ggsave(paste0(stem, ".pdf"), g, width = 5.6, height = h)
ggsave(paste0(stem, ".png"), g, width = 5.6, height = h, dpi = 400)
cat("wrote ", stem, ".{pdf,png}\n", sep = "")
cat("R ", R.version.string, " ggplot2 ", as.character(packageVersion("ggplot2")), "\n", sep = "")
