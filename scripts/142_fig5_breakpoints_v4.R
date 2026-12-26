#!/usr/bin/env Rscript
# 142: parent-strain null added to the window scan (see scripts/140, 141). Based on 63: no in-image titles/subtitles (text moves to captions) plus small layout fixes over 60_fig5_breakpoints_v2.R; no number changes.
# 60: layout fixes over 42_fig5_breakpoints.R (no number changes); see notes/25.
# Figure 5 (R version): where the detected breakpoints fall along the MSV genome.
# Replaces the matplotlib version (scripts/40_fig5_breakpoints.py, kept).
#
#   Rscript scripts/63_fig5_breakpoints_v3.R [project_root] [criterion]
#       criterion: signature_exact (default) or bp_bin_50nt
#
# Conventions followed (Heath et al. 2006 J Virol 80:11827; Martin et al. 2015 Virus Evol 1:vev003,
# RDP4 "breakpoint distribution plot"): breakpoint positions of the distinct events are counted in a
# 200-nt window slid 1 nt at a time; significance comes from 1,000 permuted breakpoint maps, with
#   local   thresholds = 95% / 99% of the permuted counts of the SAME window (grey bands), and
#   global  thresholds = 95% / 99% of the permuted maxima over all windows (dashed lines).
# A window whose count exceeds the global 99% line is a hotspot after correction for scanning
# the whole genome. The genome is circular, so windows wrap across the origin.
# The permutation null relocates every breakpoint independently, keeping the number of events
# fixed. Two nulls are drawn: all columns equally likely (length) and columns weighted by
# parsimony-informative sites (the places 3SEQ can put a breakpoint), the latter being the one
# the conclusions use.
#
# Tools: ggplot2 (histogram, envelopes), gggenes (genome track), patchwork (layout). The gene and
# region coordinates are READ from the annotation table (ANNOT below), not typed here.
#
# Inputs: results/recombination_full/msv933_3seq_triplets.csv, data/processed/msv_935.aln.fasta,
#         results/tables/sir_enrichment.csv (to check every count), <annotation table>
# Outputs: results/figures/fig5R4_breakpoints_<criterion>.png/.pdf,
#          results/tables/fig5R4_breakpoints_<criterion>_permutation.csv (per-window envelopes),
#          results/tables/fig5R4_breakpoints_<criterion>_hotspots.csv

suppressMessages({library(ggplot2); library(gggenes); library(patchwork); library(dplyr)})
args <- commandArgs(TRUE)
proj <- if (length(args) >= 1) args[1] else normalizePath(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
crit <- if (length(args) >= 2) args[2] else "signature_exact"
stopifnot(crit %in% c("signature_exact", "bp_bin_50nt"))
setwd(proj)
ANNOT <- Sys.getenv("MSV_ANNOT", unset = "results/tables/msv_gene_annotation.csv")
N_PERM <- 1000; WIN <- 200; SEED <- 20261207
L <- 2778

# ------------------------------------------------------------ annotation (read, not typed)
ann <- read.csv(ANNOT, stringsAsFactors = FALSE)
stopifnot(all(c("feature", "start", "end", "strand") %in% names(ann)))

# ------------------------------------------------------------ events from the 3SEQ output
lines <- readLines("results/recombination_full/msv933_3seq_triplets.csv")[-1]
f <- strsplit(lines, ",", fixed = TRUE)
strain <- function(h) { x <- strsplit(h, "_", fixed = TRUE)[[1]]; x[grepl("^(MSV[A-Z]|unassigned)$", x)][1] }
recs <- do.call(rbind, lapply(f, function(x) {
  bp <- trimws(strsplit(trimws(x[13]), "&", fixed = TRUE)[[1]])
  ab <- do.call(rbind, lapply(strsplit(bp, "-", fixed = TRUE), as.integer))
  data.frame(pair = paste(sort(c(strain(x[1]), strain(x[2]))), collapse = "|"),
             a1 = ab[1, 1], b1 = ab[1, 2], a2 = ab[2, 1], b2 = ab[2, 2])
}))
stopifnot(nrow(recs) == 933)
key <- if (crit == "signature_exact") paste(recs$pair, recs$a1, recs$b1, recs$a2, recs$b2) else
  paste(recs$pair, floor(round((recs$a1 + recs$b1) / 2) / 50), floor(round((recs$a2 + recs$b2) / 2) / 50))
ev <- recs[!duplicated(key), ]
mids <- c(round((ev$a1 + ev$b1) / 2), round((ev$a2 + ev$b2) / 2))
n_ev <- nrow(ev); n_bp <- length(mids)

st <- read.csv("results/tables/sir_enrichment.csv")
unit <- c(signature_exact = "signature_exact", bp_bin_50nt = "strain_pair_bp")[[crit]]
row <- st[st$scope == "933_full" & st$unit == unit & st$placement == "midpoint", ]
sir <- ann[ann$feature == "SIR", ]
in_sir <- sum(mids >= sir$start & mids <= sir$end)
stopifnot(n_ev == row$n_events, n_bp == row$n_breakpoints, in_sir == row$sir_breakpoints)

# ------------------------------------------------------------ informative columns
seqs <- readLines("data/processed/msv_935.aln.fasta")
hdr <- grepl("^>", seqs); id <- cumsum(hdr)
sq <- tapply(seqs[!hdr], id[!hdr], paste, collapse = "")
M <- do.call(rbind, strsplit(toupper(unname(sq)), ""))
stopifnot(ncol(M) == L)
info <- apply(M, 2, function(col) { t <- sort(table(col[col %in% c("A", "C", "G", "T")]), decreasing = TRUE)
  length(t) >= 2 && t[2] >= 2 })
stopifnot(sum(info) == 1293)

# ------------------------------------------------------------ circular 200-nt window counts
win_counts <- function(pos) {              # count of breakpoints in [s, s+WIN-1], circular, s = 1..L
  tab <- tabulate(pos, nbins = L)
  ext <- c(tab, tab)
  cs <- c(0, cumsum(ext))
  s <- seq_len(L)
  cs[s + WIN] - cs[s]
}
obs <- win_counts(mids)

set.seed(SEED)
perm_map <- function(w) win_counts(sample.int(L, n_bp, replace = TRUE, prob = w))
run <- function(w) {
  P <- replicate(N_PERM, perm_map(w))                       # L x N_PERM
  list(l95 = apply(P, 1, quantile, 0.95), l99 = apply(P, 1, quantile, 0.99),
       g95 = quantile(apply(P, 2, max), 0.95), g99 = quantile(apply(P, 2, max), 0.99),
       mean = rowMeans(P), P = P)
}
w_len <- rep(1, L); w_inf <- as.numeric(info)
wfile <- sprintf("results/tables/parent_strain_null_weights_%s.csv", crit)
stopifnot(file.exists(wfile))
wps_tab <- read.csv(wfile)
stopifnot(nrow(wps_tab) == L)
w_ps <- wps_tab$weight[order(wps_tab$column)]
NL <- run(w_len); NI <- run(w_inf); NP <- run(w_ps)

centre <- ((seq_len(L) - 1 + WIN / 2) %% L) + 1            # window centre column (1-based, wrapped)
pw <- data.frame(window_start = seq_len(L), centre = centre, observed = obs,
                 informative_mean = NI$mean, informative_l95 = NI$l95, informative_l99 = NI$l99,
                 parent_mean = NP$mean, parent_l95 = NP$l95, parent_l99 = NP$l99,
                 length_mean = NL$mean, length_l95 = NL$l95, length_l99 = NL$l99)
write.csv(pw, sprintf("results/tables/fig5R4_breakpoints_%s_permutation.csv", crit), row.names = FALSE)

# contiguous runs of windows above the global 99% line (informative-site null)
hot_runs <- function(over) {
  r <- rle(over); end <- cumsum(r$lengths); start <- end - r$lengths + 1
  data.frame(start = start[r$values], end = end[r$values])
}
H <- hot_runs(obs > NI$g99)
if (nrow(H)) { H$peak_count <- mapply(function(a, b) max(obs[a:b]), H$start, H$end)
  H$peak_centre <- mapply(function(a, b) centre[(a:b)[which.max(obs[a:b])]], H$start, H$end)
  H$window_nt <- WIN }
write.csv(H, sprintf("results/tables/fig5R4_breakpoints_%s_hotspots.csv", crit), row.names = FALSE)

# permutation test of the SIR count itself (events fixed; breakpoints independent under the null)
sir_cols <- sir$start:sir$end
sir_perm <- function(w) replicate(N_PERM, sum(sample.int(L, n_bp, replace = TRUE, prob = w) %in% sir_cols))
sp_l <- sir_perm(w_len); sp_i <- sir_perm(w_inf); sp_p <- sir_perm(w_ps)
p_perm <- function(x) (sum(x >= in_sir) + 1) / (N_PERM + 1)
cat(sprintf("SIR: %d of %d. permutation P: length %.4f, informative %.4f, parent-strain %.4f; null mean %.1f / %.1f / %.1f\n",
            in_sir, n_bp, p_perm(sp_l), p_perm(sp_i), p_perm(sp_p), mean(sp_l), mean(sp_i), mean(sp_p)))
cat("global 95/99, parent-strain null: ", NP$g95, NP$g99, "  informative: ", NI$g95, NI$g99, "  length: ", NL$g95, NL$g99, "\n")
print(H)

# ------------------------------------------------------------ figure
okabe <- c(len = "#0072B2", inf = "#D55E00")
dfc <- pw; dfc$x <- dfc$centre
dfc <- dfc[order(dfc$x), ]
p_env <- ggplot(dfc, aes(x)) +
  geom_ribbon(aes(ymin = 0, ymax = parent_l99), fill = "#E8E8E8") +
  geom_ribbon(aes(ymin = 0, ymax = parent_l95), fill = "#C8C8C8") +
  geom_line(aes(y = observed), colour = "black", linewidth = 0.5) +
  geom_hline(yintercept = c(NP$g95, NP$g99), colour = okabe[["inf"]], linetype = c("dotted", "dashed"), linewidth = 0.4) +
  geom_hline(yintercept = c(NL$g95, NL$g99), colour = okabe[["len"]], linetype = c("dotted", "dashed"), linewidth = 0.3, alpha = 0.7) +
  annotate("label", x = L, y = NP$g99, label = "global 99%", hjust = 1, vjust = -0.1, size = 2.1, colour = okabe[["inf"]], fill = "white", label.size = 0, border.colour = NA, label.padding = unit(0.08, "lines")) +
  annotate("label", x = L, y = NP$g95, label = "global 95%", hjust = 1, vjust = 1.2, size = 2.1, colour = okabe[["inf"]], fill = "white", label.size = 0, border.colour = NA, label.padding = unit(0.08, "lines")) +
  scale_x_continuous(limits = c(0, L), expand = c(0, 0)) +
  labs(x = NULL, y = sprintf("breakpoints per %d-nt window", WIN),
       subtitle = NULL) +
  theme_classic(base_size = 7) +
  theme(plot.subtitle = element_text(size = 5.8, colour = "#444444"), axis.text = element_text(colour = "black"))

# gene / region track from the annotation table (gggenes). Overlapping reading frames (Rep/RepA share the
# 3' end) are put on separate lanes by strand and then by start, not by hand.
ann$dir <- ann$strand == "+"
gtrack <- ann[ann$type == "gene", ]
gtrack$lane <- ifelse(gtrack$strand == "+", 1, 0)
gtrack$lane[gtrack$feature == "RepA"] <- -1
rtrack <- ann[ann$type == "region", ]
rtrack$lab <- ifelse(duplicated(rtrack$feature), "", rtrack$feature)
p_map <- ggplot() +
  geom_rect(data = rtrack, aes(xmin = start, xmax = end, ymin = -1.6, ymax = 1.6, fill = feature), alpha = 0.35, colour = NA) +
  geom_text(data = rtrack, aes(x = (start + end) / 2, y = 1.95, label = feature), size = 2.2) +
  geom_gene_arrow(data = gtrack, aes(xmin = start, xmax = end, y = lane, fill = feature, forward = dir),
                  arrowhead_height = unit(3, "mm"), arrow_body_height = unit(2.2, "mm")) +
  geom_gene_label(data = gtrack, aes(xmin = start, xmax = end, y = lane, label = feature), height = unit(2.5, "mm"), grow = FALSE) +
  scale_x_continuous(limits = c(0, L), expand = c(0, 0), name = "alignment column (2,778; circular, origin at both ends)") +
  scale_y_continuous(limits = c(-1.7, 2.3)) +
  scale_fill_manual(values = c(MP = "#CCBB44", CP = "#4477AA", Rep = "#EE6677", RepA = "#EE99AA", SIR = "#999999", LIR = "#BBBBBB"), guide = "none") +
  theme_genes() + theme(text = element_text(size = 7), axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank())

fig <- p_env / p_map + plot_layout(heights = c(3.2, 1)) + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 10))
out <- sprintf("results/figures/fig5R4_breakpoints_%s", crit)
ggsave(paste0(out, ".png"), fig, width = 7.2, height = 3.6, dpi = 400, bg = "white")
ggsave(paste0(out, ".pdf"), fig, width = 7.2, height = 3.6, bg = "white")
cat(R.version.string, "| ggplot2", as.character(packageVersion("ggplot2")), "| gggenes",
    as.character(packageVersion("gggenes")), "| patchwork", as.character(packageVersion("patchwork")), "\n")
