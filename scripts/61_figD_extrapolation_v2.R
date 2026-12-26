#!/usr/bin/env Rscript
# 61: layout fixes over 55_figD_extrapolation.R (no number changes); see notes/25.
# Figure D: the corrected event count against the number of flagged children m; the range is an extrapolation.
#   Rscript scripts/61_figD_extrapolation_v2.R [project_root] [criterion: signature_exact | bp_bin_50nt]
# Reads : results/tables/figD_extrapolation_m.csv (scripts/54), detection_correction_inversion.csv (m = 933 intervals)
# Writes: results/figures/figD2_extrapolation_<criterion>.png/.pdf, results/tables/figD2_extrapolation_<criterion>_check.csv
# Panel a: K-hat(m) holding the real distinct count fixed (66 exact signatures; 50 in 50-nt bins), under eq. (2) and
#          eq. (2) + c*m. The fitting range of the simulations (m <= 300) is shaded; the screen (m = 933) is marked,
#          with the bootstrap interval of each model at m = 933 only (the only m at which one was saved).
# Panel b: the spurious term c*m that separates the two models, against m.
# Nothing is estimated here. Where D is unreachable at that m (model ceiling < D) the curve is not drawn.
suppressMessages({library(ggplot2); library(patchwork); library(dplyr)})
args <- commandArgs(TRUE)
proj <- if (length(args) >= 1) args[1] else normalizePath(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
crit <- if (length(args) >= 2) args[2] else "signature_exact"
stopifnot(crit %in% c("signature_exact", "bp_bin_50nt")); setwd(proj)
unit <- if (crit == "signature_exact") "signatures" else "50-nt classes"
cv <- read.csv("results/tables/figD_extrapolation_m.csv") |> filter(criterion == crit, is.finite(K_hat), K_hat < 1e4)
iv <- read.csv("results/tables/detection_correction_inversion.csv") |> filter(criterion == crit)
stopifnot(nrow(iv) == 2)
lab <- c(dirichlet = "eq. (2): clade-share occupancy", dirichlet_fp = "eq. (2) + c*m spurious classes")
col <- c(dirichlet = "#0072B2", dirichlet_fp = "#D55E00")
cv$model <- factor(cv$model, names(lab)); iv$model <- factor(iv$model, names(lab))
Dobs <- unique(cv$D_obs); stopifnot(length(Dobs) == 1)
at933 <- cv |> filter(m == 933)
stopifnot(all(abs(at933$K_hat[match(iv$model, at933$model)] - iv$K_hat) / iv$K_hat < 0.015))
ymax <- 320
p_a <- ggplot(cv, aes(m, K_hat, colour = model)) +
  annotate("rect", xmin = 80, xmax = 300, ymin = 0, ymax = ymax, fill = "grey90") +
  annotate("text", x = 190, y = ymax * 0.03, label = "simulations fitted\nhere (m <= 300)", size = 2.1, vjust = 0, colour = "grey30", lineheight = 0.9) +
  geom_vline(xintercept = 933, linetype = "dotted", colour = "grey30") +
  geom_line(linewidth = 0.8) +
  geom_errorbar(data = iv, aes(x = 933, y = K_hat, ymin = K_hat_lo95, ymax = K_hat_hi95), width = 22, linewidth = 0.5, show.legend = FALSE) +
  geom_point(data = iv, aes(x = 933, y = K_hat), size = 1.5, show.legend = FALSE) +
  geom_text(data = iv, aes(x = 905, y = K_hat, label = sprintf("%.1f  (95%% interval %.0f-%.0f)", K_hat, K_hat_lo95, K_hat_hi95)), hjust = 1, size = 2.2, show.legend = FALSE, nudge_y = c(14, -22)) +
  annotate("text", x = 925, y = ymax * 0.97, label = "real screen\nm = 933", size = 2.2, hjust = 1, vjust = 1, colour = "grey30") +
  scale_colour_manual(values = col, labels = lab, name = NULL) +
  scale_x_continuous(breaks = c(100, 300, 500, 700, 933), expand = c(0, 0)) +
  coord_cartesian(xlim = c(80, 1010), ylim = c(0, ymax), expand = FALSE) +
  labs(x = "flagged children, m", y = "corrected event count, K-hat",
       title = sprintf("K-hat for the observed D = %d distinct classes held fixed", Dobs)) +
  theme_classic(base_size = 7) + theme(legend.position = c(0.66, 0.66), legend.background = element_blank(), legend.key.size = unit(3, "mm"), axis.text = element_text(colour = "black"),
                                      plot.title = element_text(size = 6.6))
sp <- cv |> filter(model == "dirichlet_fp")
sp933 <- sp$spurious_cm[sp$m == 933]
p_b <- ggplot(sp, aes(m, spurious_cm)) +
  annotate("rect", xmin = 80, xmax = 300, ymin = -Inf, ymax = Inf, fill = "grey90") +
  geom_vline(xintercept = 933, linetype = "dotted", colour = "grey30") +
  geom_line(colour = col[["dirichlet_fp"]], linewidth = 0.8) +
  geom_point(data = sp |> filter(m == 933), colour = col[["dirichlet_fp"]], size = 1.6) +
  annotate("label", x = 1000, y = min(sp$spurious_cm) * 1.6, hjust = 1, vjust = 0, fill = "white", label.size = 0, border.colour = NA, size = 2.3,
           label = sprintf("%.0f of the %d observed %s at m = 933\n(%.0f at m = 300, the edge of the fitted range)", sp933, Dobs, unit, sp$spurious_cm[sp$m == 300])) +
  scale_x_continuous(breaks = c(100, 300, 500, 700, 933), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0.02, 0.3))) + coord_cartesian(xlim = c(80, 1010), expand = FALSE) +
  labs(x = "flagged children, m", y = paste("spurious", unit, "c*m"), title = "The term that separates the two models grows linearly in m") +
  theme_classic(base_size = 7) + theme(axis.text = element_text(colour = "black"), plot.title = element_text(size = 6.6))
fig <- p_a / p_b + plot_layout(heights = c(1.5, 1)) + plot_annotation(tag_levels = "a") & theme(plot.tag = element_text(face = "bold", size = 9))
out <- paste0("results/figures/figD2_extrapolation_", crit)
ggsave(paste0(out, ".png"), fig, width = 4.6, height = 5, dpi = 400, bg = "white")
ggsave(paste0(out, ".pdf"), fig, width = 4.6, height = 5, bg = "white")
chk <- data.frame(model = as.character(iv$model), K_hat_figure_933 = at933$K_hat[match(iv$model, at933$model)], K_hat_table = iv$K_hat,
                  lo95 = iv$K_hat_lo95, hi95 = iv$K_hat_hi95)
write.csv(chk, paste0("results/tables/figD2_extrapolation_", crit, "_check.csv"), row.names = FALSE); print(chk)
cat(R.version.string, "| ggplot2", as.character(packageVersion("ggplot2")), "\n")
