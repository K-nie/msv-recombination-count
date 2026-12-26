#!/usr/bin/env Rscript
# 66: no in-image titles/subtitles (text moves to captions) plus small layout fixes over 53_figA_occupancy_schematic_v3.R; no number changes.
# Figure A v3 (toy panel b has its own palette, white = no exchange): a triplet screen samples children, not events (occupancy schematic). Panel b is now a toy tree (illustration, not data).
#   Rscript scripts/53_figA_occupancy_schematic_v4.R [project_root]
# Reads : results/msv_timetree.nex (dated tree), results/recombination_full/msv933_3seq_triplets.csv (screen)
# Writes: results/figures/figA_occupancy_schematic_v4.png/.pdf, results/tables/figA_occupancy_schematic_v4_classes.csv,
#         results/tables/figA_occupancy_schematic_v4_check.csv
# Panel a: the real dated tree; one tile per genome = its one best-triplet exact-signature class (same class
#          definition as scripts/17 and 27: strain pair + both breakpoint-interval midpoints).
# Panel b: the idea as a flow (K events -> m flagged children -> D distinct signatures), numbers from the data.
# Panel c: rank-abundance of the 66 classes (children per class), same colours as panel a.
# Everything quoted is computed here; nothing is typed except the flow-diagram wording.
suppressMessages({library(ape); library(treeio); library(ggtree); library(ggplot2); library(patchwork); library(dplyr)})
args <- commandArgs(TRUE)
proj <- if (length(args) >= 1) args[1] else normalizePath(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
setwd(proj)

# ---- screen: best triplet per child (first 13 fields; extra trailing fields are alternative signatures)
raw <- read.table("results/recombination_full/msv933_3seq_triplets.csv", sep = ",", header = FALSE, skip = 1,
                  quote = "", fill = TRUE, col.names = paste0("V", 1:20), stringsAsFactors = FALSE)[, 1:13]
names(raw) <- c("P", "Q", "C", "m", "n", "k", "p", "HS", "logp", "DS1", "DS2", "minrec", "bp")
strain <- function(h) vapply(strsplit(h, "_"), function(f) { x <- f[grepl("^(MSV[A-Z]|unassigned)$", f)]; if (length(x)) x[1] else "unknown" }, "")
mid <- function(s) { p <- strsplit(trimws(strsplit(s, "&")[[1]]), "-"); vapply(p, function(z) mean(as.numeric(z)), 0) }
mids <- lapply(raw$bp, mid)
raw <- raw[lengths(mids) == 2, ]; mids <- mids[lengths(mids) == 2]
raw$pair <- paste(pmin(strain(raw$P), strain(raw$Q)), pmax(strain(raw$P), strain(raw$Q)), sep = " x ")
raw$sig <- paste(raw$pair, vapply(mids, function(z) z[1], 0), vapply(mids, function(z) z[2], 0))
raw$acc <- sub("_.*", "", raw$C)
m <- nrow(raw); mult <- sort(table(raw$sig), decreasing = TRUE)
stopifnot(m == 933, length(mult) == 66, max(mult) == 234, sum(raw$pair == "MSVB x MSVG") == 587, anyDuplicated(raw$acc) == 0)

ntop <- 6
cls <- data.frame(sig = names(mult), children = as.integer(mult), rank = seq_along(mult), stringsAsFactors = FALSE)
cls$label <- ifelse(cls$rank <= ntop, sub(" ", "\n", paste0(raw$pair[match(cls$sig, raw$sig)], ", bp ", sub("^[A-Za-z]+ x [A-Za-z]+ ", "", cls$sig))), "other")
write.csv(cls[, c("rank", "sig", "children")], "results/tables/figA_occupancy_schematic_v4_classes.csv", row.names = FALSE)
okabe <- c("#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00")
leg <- vapply(seq_len(ntop), function(i) { r <- raw[match(cls$sig[i], raw$sig), ]; z <- mid(r$bp)
  sprintf("%s, breakpoints %d / %d (%d children)", gsub("MSV", "MSV-", r$pair), round(z[1]), round(z[2]), cls$children[i]) }, "")
cls$col <- ifelse(cls$rank <= ntop, okabe[pmin(cls$rank, ntop)], "#BBBBBB")
raw$class <- factor(ifelse(raw$sig %in% cls$sig[1:ntop], match(raw$sig, cls$sig), 0))
lv <- c("0", as.character(1:ntop))
labs_cls <- c("other (60 classes)", sprintf("class %d: %s", 1:ntop, leg))
# ---- tree
bt <- read.beast("results/msv_timetree.nex"); phy <- as.phylo(bt)
acc_tip <- sub("_.*", "", phy$tip.label)
stopifnot(all(acc_tip %in% raw$acc), length(acc_tip) == 933)
tile <- data.frame(class = raw$class[match(acc_tip, raw$acc)], row.names = phy$tip.label)
pal <- setNames(c("#BBBBBB", okabe), lv)
p_tree <- ggtree(phy, size = 0.12, colour = "grey30") + theme_tree2(base_size = 7) + scale_x_continuous(breaks = c(0, 500, 1000)) +
  labs(x = "years from the root (dated tree)")
p_a <- gheatmap(p_tree, tile, width = 0.09, colnames = FALSE, color = NA, offset = 40) +
  scale_fill_manual(values = pal, breaks = lv, labels = labs_cls, name = "screen's best-triplet class\nof each genome (one tile per genome)", na.value = "white") +
  theme(axis.text = element_text(size = 6), axis.title = element_text(size = 7), legend.position = "right", legend.direction = "vertical", legend.text = element_text(size = 5.4), legend.title = element_text(size = 6),
        legend.key.size = unit(2.6, "mm"), plot.margin = margin(2, 2, 2, 2))

p_a_leg <- p_a   # keep the version with the legend
# ---- panel c: rank-abundance
rk <- cls; rk$fill <- ifelse(rk$rank <= ntop, okabe[pmin(rk$rank, ntop)], "#BBBBBB")
p_c <- ggplot(rk) + geom_rect(aes(xmin = rank - 0.43, xmax = rank + 0.43, ymin = 0.5, ymax = children, fill = I(fill))) +
  scale_y_log10(breaks = c(1, 10, 100), expand = c(0, 0)) + coord_cartesian(ylim = c(0.5, 400)) +
  annotate("text", x = 66, y = 40, hjust = 1, size = 2.3, lineheight = 0.95,
           label = sprintf("%d singletons, %d doubletons\n%d children in %d classes", sum(rk$children == 1), sum(rk$children == 2), m, nrow(rk))) +
  labs(x = "signature class, ranked by number of children", y = "children carrying the class") +
  theme_classic(base_size = 7) + theme(axis.text = element_text(colour = "black"), plot.margin = margin(2, 2, 14, 2))

# ---- panel b: toy picture (illustration only; the real numbers are in the caption line)
toy <- read.tree(text = "((((t1,t2),(t3,t4)),((t5,t6),t7)),(((t8,t9),t10),((t11,t12),(t13,t14))),((t15,t16),(t17,t18)));")
ev <- list(E1 = c("t1", "t7"), E2 = c("t8", "t10"), E3 = c("t11", "t12"))        # tips whose MRCA carries the event
hid <- c("t3", "t4")                                                              # E4: nested in E1's clade; its children report E1
node_of <- function(tips) getMRCA(toy, c(tips[1], tips[2]))
nE <- c(E1 = node_of(c("t1", "t7")), E2 = node_of(c("t8", "t10")), E3 = node_of(c("t11", "t12")), E4 = node_of(hid))
tipsE <- lapply(nE, function(n) toy$tip.label[ape::prop.part(toy)[[n - Ntip(toy)]]])
cls_tip <- setNames(rep("none", Ntip(toy)), toy$tip.label)
for (e in c("E1", "E2", "E3")) cls_tip[tipsE[[e]]] <- e                              # E4's children report E1 (best triplet)
K_toy <- length(nE); m_toy <- sum(cls_tip != "none"); D_toy <- length(unique(cls_tip[cls_tip != "none"]))
stopifnot(K_toy == 4, m_toy == 12, D_toy == 3)
ecol <- c(E1 = "#882255", E2 = "#332288", E3 = "#CC6677", none = "#FFFFFF")   # toy-only palette: not used in panels a, c
pt <- ggtree(toy, size = 0.4, ladderize = FALSE)
d <- pt$data; tipd <- d[d$isTip, ]; tipd$cls <- cls_tip[tipd$label]; tipd$hidden <- tipd$label %in% hid
mk <- d[d$node %in% nE, ]; mk$ev <- names(nE)[match(mk$node, nE)]; mk$xm <- mk$x - (mk$x - d$x[match(mk$parent, d$node)]) / 2
p_toy <- pt + geom_point(data = mk, aes(xm, y), shape = 8, size = 2, colour = "black", stroke = 0.6, inherit.aes = FALSE) +
  geom_text(data = mk, aes(xm, y, label = ev), colour = "black", size = 1.9, vjust = -1.1, inherit.aes = FALSE) +
  geom_point(data = tipd, aes(x, y, fill = cls), shape = 21, size = 2.1, colour = "grey25", stroke = 0.3, inherit.aes = FALSE) +
  geom_point(data = tipd[tipd$hidden, ], aes(x, y), shape = 21, size = 3.4, colour = "black", fill = NA, stroke = 0.5, inherit.aes = FALSE) +
  scale_fill_manual(values = ecol, guide = "none") + coord_cartesian(clip = "off") +
  theme(plot.margin = margin(2, 8, 2, 2))
bar <- data.frame(cls = names(table(cls_tip[cls_tip != "none"])), n = as.integer(table(cls_tip[cls_tip != "none"])))
p_bar <- ggplot(bar, aes(n, reorder(cls, n), fill = cls)) + geom_col(width = 0.65, colour = "grey25", linewidth = 0.3) +
  geom_text(aes(label = n), hjust = -0.3, size = 2.2) + scale_fill_manual(values = ecol, guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "children per class", y = NULL) +
  theme_classic(base_size = 6) + theme(plot.title = element_text(size = 6.2, hjust = 0), axis.text = element_text(colour = "black"))
note_b <- ggplot() + annotate("text", x = 0, y = 0, hjust = 0, size = 2.0, lineheight = 1.05,
  label = paste0(sprintf("Toy example (illustration, not data): K = %d true events (stars),\nm = %d flagged children, D = %d classes, so D < K.\n", K_toy, m_toy, D_toy), "Ring: E4 sits inside E1's clade,\n",
                 "so its two children report E1 and E4 is never seen. White: genomes with no\n",
                 "exchange. A bigger sample adds genomes, clades and events, so D keeps growing.\n",
                 sprintf("Real screen: K unknown, m = %d flagged children, D = %d classes.", m, nrow(rk)))) +
  coord_cartesian(xlim = c(0, 1), ylim = c(-1, 1)) + theme_void()

p_b_toy <- p_toy + labs(tag = "b")
fig <- (p_a + labs(tag = "a")) + p_b_toy + p_bar + note_b + (p_c + labs(tag = "c")) + guide_area() +
  plot_layout(design = "ABC\nABC\nADD\nAEE\nAEE\nAFF", widths = c(0.9, 0.8, 0.8), heights = c(1, 1, 1.15, 1, 1, 0.9), guides = "collect") &
  theme(plot.tag = element_text(face = "bold", size = 9))
dir.create("results/figures", showWarnings = FALSE)
ggsave("results/figures/figA_occupancy_schematic_v4.png", fig, width = 7.2, height = 5.4, dpi = 400, bg = "white")
ggsave("results/figures/figA_occupancy_schematic_v4.pdf", fig, width = 7.2, height = 5.4, bg = "white")
chk <- data.frame(item = c("children (m)", "distinct exact signatures (D)", "largest class", "MSVB x MSVG strain-pair children", "singletons", "doubletons"),
                  value = c(m, nrow(rk), max(mult), sum(raw$pair == "MSVB x MSVG"), sum(rk$children == 1), sum(rk$children == 2)))
write.csv(chk, "results/tables/figA_occupancy_schematic_v4_check.csv", row.names = FALSE); print(chk)
cat(R.version.string, "| ggplot2", as.character(packageVersion("ggplot2")), "| ggtree", as.character(packageVersion("ggtree")), "\n")
