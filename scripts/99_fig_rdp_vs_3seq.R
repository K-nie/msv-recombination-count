# Figure: what RDP5CL and the 3SEQ screen each recover of a known event count.
#
# Input   results/tables/rdp5_vs_3seq_n933.csv  (scripts/90_parse_rdp5.py)
# Output  results/figures/fig9_rdp_vs_3seq.{png,pdf}
#
# Panel a sets each method's reported count against the true number of
# topology-changing events, on log axes, with the 1:1 line and a fitted power
# law per method. Panel b is the same data as a recovery fraction against the
# recombination rate.
#
# House style: no title inside the figure, lowercase bold panel letters,
# colourblind-safe palette, sans-serif.

suppressPackageStartupMessages({
  library(ggplot2); library(patchwork)
})

# Run from the project root.
root <- getwd()
stopifnot(dir.exists(file.path(root, "results/tables")))

d <- read.csv(file.path(root, "results/tables/rdp5_vs_3seq_n933.csv"),
              stringsAsFactors = FALSE)

# Checks against the source, not assumptions about it.
stopifnot(nrow(d) == 40L)
stopifnot(all(d$n == 933L))
stopifnot(all(d$rdp_events >= d$rdp_events_two_or_more_methods))
stopifnot(all(d$true_events > 0))

long <- rbind(
  data.frame(rho = d$rho_per_site, true_events = d$true_events,
             reported = d$rdp_events, method = "RDP5CL, all events"),
  data.frame(rho = d$rho_per_site, true_events = d$true_events,
             reported = d$rdp_events_two_or_more_methods,
             method = "RDP5CL, two or more methods"),
  data.frame(rho = d$rho_per_site, true_events = d$true_events,
             reported = d$seq3_signatures, method = "3SEQ, exact signatures"))
long$method <- factor(long$method, levels = c("3SEQ, exact signatures",
                                              "RDP5CL, all events",
                                              "RDP5CL, two or more methods"))
long$recovery <- long$reported / long$true_events

pal <- c("3SEQ, exact signatures" = "#999999",
         "RDP5CL, all events" = "#0072B2",
         "RDP5CL, two or more methods" = "#E69F00")

base <- theme_bw(base_size = 9, base_family = "sans") +
  theme(panel.grid.minor = element_blank(),
        legend.position = "bottom", legend.title = element_blank(),
        legend.key.size = unit(3, "mm"),
        plot.tag = element_text(face = "bold", size = 10))

pos <- subset(long, reported > 0)
n_zero <- sum(long$reported == 0)
cat(sprintf("panel a omits %d of %d points with a reported count of zero, ",
            n_zero, nrow(long)),
    "which log axes cannot show; panel b is linear and shows them\n", sep = "")

pa <- ggplot(pos, aes(true_events, reported, colour = method)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey40", linewidth = 0.3) +
  geom_point(size = 1.1, alpha = 0.85) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.5,
              show.legend = FALSE) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = pal) +
  labs(x = "true topology-changing events in the ancestry",
       y = "events reported") +
  base

pb <- ggplot(long, aes(factor(signif(rho, 1)), recovery, colour = method)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40",
             linewidth = 0.3) +
  geom_point(position = position_dodge(width = 0.55), size = 1.1, alpha = 0.85) +
  stat_summary(fun = median, geom = "crossbar", width = 0.45, linewidth = 0.3,
               position = position_dodge(width = 0.55), show.legend = FALSE) +
  scale_colour_manual(values = pal) +
  # Linear, not log: two replicates at the lowest rate have a recovery of zero
  # (RDP found nothing in two, 3SEQ found nothing in two), and a log axis would
  # drop those points without saying so.
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = expression(paste("recombination rate per site (", rho, ")")),
       y = "reported / true") +
  base

fig <- (pa | pb) + plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom")

dir.create(file.path(root, "results/figures"), showWarnings = FALSE,
           recursive = TRUE)
ggsave(file.path(root, "results/figures/fig9_rdp_vs_3seq.png"), fig,
       width = 183, height = 95, units = "mm", dpi = 300)
ggsave(file.path(root, "results/figures/fig9_rdp_vs_3seq.pdf"), fig,
       width = 183, height = 95, units = "mm")
cat("wrote results/figures/fig9_rdp_vs_3seq.{png,pdf}\n")
