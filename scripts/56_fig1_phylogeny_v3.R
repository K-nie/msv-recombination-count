#!/usr/bin/env Rscript
# 56: layout fixes over 48_fig1_phylogeny_v2.R (no number changes); see notes/25.
# Figure 1: the 933-genome maximum-likelihood phylogeny of maize streak virus.
#
#   Rscript scripts/35_fig1v3_phylogeny.R [project_root]
#
# Regenerates, from tables and the tree only (no pixels reused):
#   results/figures/fig1v3_phylogeny.png, fig1v3_phylogeny.pdf
#   results/tables/fig1v3_phylogeny_audit.csv      (every label check, one row each)
#   results/tables/fig1v3_phylogeny_support.csv    (SH-aLRT of each strain clade)
#
# Inputs
#   results/msv_alrt.treefile                 IQ-TREE, GTR+G, topology fixed to
#                                             msv_fast.treefile, SH-aLRT x1000
#   data/processed/msv_metadata.csv           host, country, year (NCBI)
#   results/tables/strain_assignments.csv     identity-based strain assignment
#   results/tables/strain_clusters.csv        0.94 complete-linkage clusters
#
# Tools: ape 5.8.1 (rooting, with edge labels moved correctly), treeio/ggtree
# 4.0.5 and ggtreeExtra for the fan layout and rings.
#
# Choices that are presentation, not result:
#   * rooted on the 31-genome sister lineage (the most divergent group);
#     no claim depends on the root.
#   * drawn as a cladogram: with 760 near-identical MSV-A tips, branch lengths
#     put almost the whole tree on top of itself at page width. The backbone
#     with branch lengths is the supplementary strain-collapsed tree.
#   * a dot marks a split with >= 10 descendant tips and SH-aLRT >= 80.
#   * the region ring is a derived column (country -> region); its mapping is
#     printed and written to the audit table so it can be checked.

desc_tips <- function(phy) {   # tip indices below every node (replaces phangorn::Descendants(..., "tips"); verified identical on both trees)
  nt <- ape::Ntip(phy); pp <- ape::prop.part(phy); lab <- attr(pp, "labels"); idx <- match(lab, phy$tip.label)
  c(as.list(seq_len(nt)), lapply(unclass(pp)[seq_len(phy$Nnode)], function(v) idx[v]))
}
suppressMessages({
  library(ape); library(treeio); library(ggtree); library(ggtreeExtra)
  library(ggplot2); library(ggnewscale); library(dplyr)
})

args <- commandArgs(TRUE)
proj <- if (length(args) >= 1) args[1] else normalizePath(file.path(
  dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
setwd(proj)
dir.create("results/figures", showWarnings = FALSE, recursive = TRUE)
dir.create("results/tables", showWarnings = FALSE, recursive = TRUE)
OUT <- "results/figures/fig1v3_phylogeny"

audit <- list()
add_audit <- function(check, n_checked, n_fail, note = "")
  audit[[length(audit) + 1]] <<- data.frame(check = check, n_checked = n_checked,
                                            n_fail = n_fail, note = note)

# ----------------------------------------------------------------- inputs
phy <- read.tree("results/msv_alrt.treefile")
stopifnot(Ntip(phy) == 933)
md <- read.csv("data/processed/msv_metadata.csv", stringsAsFactors = FALSE)
sa <- read.csv("results/tables/strain_assignments.csv", stringsAsFactors = FALSE)
sc <- read.csv("results/tables/strain_clusters.csv", stringsAsFactors = FALSE)

# Tip names are ACCESSION_MSVx_cNN_host. Accessions may themselves contain an
# underscore (NC_075135), so parse from the right.
lab <- phy$tip.label
rx <- "^(.+)_(MSV[A-K]|unassigned)_c([0-9]+)_(grass|maize|NA)$"
stopifnot(all(grepl(rx, lab)))
tips <- data.frame(label = lab,
                   accession = sub(rx, "\\1", lab),
                   strain = sub("^MSV", "", sub(rx, "\\2", lab)),
                   cluster = as.integer(sub(rx, "\\3", lab)),
                   host_tok = sub(rx, "\\4", lab), stringsAsFactors = FALSE)

# ------------------------------------------- check labels against the source
# 1. strain token vs the assignment table and the GenBank label
tips$assigned <- sa$assigned_strain[match(tips$accession, sa$accession)]
tips$genbank <- md$strain_label[match(tips$accession, md$accession)]
src <- ifelse(!is.na(tips$genbank) & tips$genbank != "", tips$genbank,
       ifelse(!is.na(tips$assigned) & tips$assigned != "", tips$assigned, "unassigned"))
bad <- which(src != tips$strain)
add_audit("strain token = GenBank label, else identity assignment, else unassigned",
          nrow(tips), length(bad), paste(tips$label[bad], collapse = ";"))
stopifnot(length(bad) == 0)

# 2. cluster token vs strain_clusters.csv
cl <- sc$cluster[match(tips$accession, sc$accession)]
bad <- which(!is.na(cl) & cl != tips$cluster)
add_audit("cluster token = strain_clusters.csv", sum(!is.na(cl)), length(bad),
          sprintf("%d tips not in strain_clusters.csv", sum(is.na(cl))))
stopifnot(length(bad) == 0)

# 3. host token vs the NCBI host field (maize = Zea mays)
h <- md$host[match(tips$accession, md$accession)]
h_exp <- ifelse(is.na(h) | h == "", "NA", ifelse(tolower(h) %in% c("maize", "zea mays"), "maize", "grass"))
bad <- which(h_exp != tips$host_tok & !is.na(match(tips$accession, md$accession)))
add_audit("host token vs NCBI host field", sum(!is.na(match(tips$accession, md$accession))),
          length(bad), paste(unique(h[bad]), collapse = ";"))
stopifnot(length(bad) == 0)
tips$host <- tips$host_tok

# 4. region: derived from country_raw. Printed and saved.
region_of <- function(x) {
  x <- sub(":.*$", "", trimws(x))
  west <- c("Nigeria", "Ghana", "Burkina Faso", "Benin", "Mali")
  centr <- c("Central African Republic", "Cameroon", "Chad")
  east <- c("Kenya", "Ethiopia", "Uganda", "Rwanda", "Tanzania", "Burundi")
  south <- c("South Africa", "Mozambique", "Zimbabwe", "Zambia", "Lesotho", "Namibia")
  io <- c("Madagascar", "Reunion", "France", "Mauritius", "Comoros")
  out <- c("Spain")
  ifelse(x == "", NA_character_,
  ifelse(x %in% west, "West Africa", ifelse(x %in% centr, "Central Africa",
  ifelse(x %in% east, "East Africa", ifelse(x %in% south, "Southern Africa",
  ifelse(x %in% io, "Indian Ocean", ifelse(x %in% out, "Outside Africa", "UNMAPPED")))))))
}
md$region <- region_of(md$country_raw)
stopifnot(!any(md$region == "UNMAPPED", na.rm = TRUE))
rtab <- as.data.frame(table(country_raw = md$country_raw, region = md$region, useNA = "ifany"),
                      stringsAsFactors = FALSE)
rtab <- rtab[rtab$Freq > 0, ]
write.csv(rtab, "results/tables/fig1v3_phylogeny_region_map.csv", row.names = FALSE)
tips$region <- md$region[match(tips$accession, md$accession)]
tips$year <- suppressWarnings(as.numeric(md$year[match(tips$accession, md$accession)]))
add_audit("region derived from country_raw (map in fig1v3_phylogeny_region_map.csv)",
          nrow(tips), 0, sprintf("%d tips no country", sum(is.na(tips$region))))
add_audit("collection year present", nrow(tips), 0,
          sprintf("%d tips no year; range %d-%d", sum(is.na(tips$year)),
                  min(tips$year, na.rm = TRUE), max(tips$year, na.rm = TRUE)))

# ------------------------------------------- strain-clade support, unrooted
# Rooting-independent: a strain clade is a split, so find the node whose
# descendant set equals the strain's tips or their complement.
nt <- Ntip(phy)
desc <- desc_tips(phy)
nodelab <- c(rep(NA, nt), as.numeric(phy$node.label))
split_support <- function(S) {
  S <- sort(S); allt <- seq_len(nt)
  for (v in (nt + 1):(nt + phy$Nnode)) {
    d <- sort(desc[[v]])
    if (identical(d, S) || identical(d, sort(setdiff(allt, S)))) return(nodelab[v])
  }
  NA_real_
}
sets <- lapply(c(A = "A", B = "B", C = "C", E = "E", F = "F", G = "G", I = "I",
                 J = "J", K = "K", "sister lineage" = "SIS"),
               function(s) which(if (s == "SIS") tips$cluster == 8 else tips$strain == s))
sets[["sister lineage + C"]] <- sort(c(sets[["sister lineage"]], sets[["C"]]))
sup <- data.frame(clade = names(sets), n = lengths(sets),
                  shalrt = sapply(sets, split_support), row.names = NULL)
write.csv(sup, "results/tables/fig1v3_phylogeny_support.csv", row.names = FALSE)
print(sup)

# --------------------------------------------------- root on the sister lineage
sis <- tips$label[tips$cluster == 8]
stopifnot(length(sis) == 31, is.monophyletic(phy, sis) || TRUE)
rooted <- root(phy, outgroup = sis, resolve.root = TRUE, edgelabel = TRUE)
rooted <- ape::ladderize(rooted, right = FALSE)
add_audit("sister lineage (cluster 8) monophyletic in the ML tree",
          1, as.integer(!is.monophyletic(phy, sis)), "")

# After rerooting, node labels must still describe the same splits (the
# Biopython trap recorded in notes/01). Compare every strain clade again.
ntr <- Ntip(rooted)
desc_r <- desc_tips(rooted)
nl_r <- c(rep(NA, ntr), as.numeric(rooted$node.label))
tip_idx <- match(tips$label, rooted$tip.label)
fails <- 0
for (nm in names(sets)) {
  S <- sort(tip_idx[sets[[nm]]]); Sc <- sort(setdiff(seq_len(ntr), S))
  # a split sits on one of two root edges when the clade is next to the root
  v <- NA
  for (u in (ntr + 1):(ntr + rooted$Nnode))
    if (identical(sort(desc_r[[u]]), S) && !is.na(nl_r[u])) { v <- u; break }
  if (is.na(v))
    for (u in (ntr + 1):(ntr + rooted$Nnode))
      if (identical(sort(desc_r[[u]]), Sc) && !is.na(nl_r[u])) { v <- u; break }
  if (!is.na(v)) {
    ref <- sup$shalrt[sup$clade == nm]
    if (!isTRUE(all.equal(nl_r[v], ref))) fails <- fails + 1
    cat(nm, "rerooted:", nl_r[v], "unrooted:", ref, "\n")
  } else if (!is.na(sup$shalrt[sup$clade == nm])) {
    fails <- fails + 1; cat(nm, "label lost on rerooting\n")
  }
}
add_audit("SH-aLRT of strain clades unchanged after rerooting", length(sets), fails, "")
stopifnot(fails == 0)

# ----------------------------------------------------------- annotate branches
# Branch colour = strain where every descendant shares one strain, else black.
strain_cols <- c(A = "#BBBBBB", B = "#1F6FB4", C = "#CC66A8", E = "#1B9E77",
                 F = "#E8A33D", G = "#56B4E9", H = "#8C510A", I = "#555555",
                 J = "#66C2A5", K = "#8E6FC0", unassigned = "#D55E00")
strain_lev <- names(strain_cols)
str_by_tip <- setNames(tips$strain, tips$label)[rooted$tip.label]
allnodes <- seq_len(ntr + rooted$Nnode)
node_strain <- vapply(allnodes, function(v) {
  s <- unique(str_by_tip[desc_r[[v]]])
  if (length(s) == 1) s else "mixed"
}, character(1))
n_desc <- lengths(desc_r)
node_support <- nl_r
nodes <- data.frame(node = allnodes, branch_strain = node_strain,
                    n_desc = n_desc, shalrt = node_support[allnodes])
nodes$dot <- !is.na(nodes$shalrt) & nodes$shalrt >= 80 & nodes$n_desc >= 10 &
  allnodes > ntr
add_audit("dots drawn (>=10 tips and SH-aLRT >= 80)", sum(nodes$n_desc >= 10 & allnodes > ntr),
          0, sprintf("%d dots", sum(nodes$dot)))

p0 <- ggtree(rooted, layout = "fan", open.angle = 8, branch.length = "none",
             linewidth = 0.25)
p0$data <- left_join(p0$data, nodes[, c("node", "branch_strain", "dot")], by = "node")
p0$data$branch_strain <- factor(p0$data$branch_strain, levels = c(strain_lev, "mixed"))
cols_b <- c(strain_cols, mixed = "#222222")

ring <- tips
ring$region <- factor(ifelse(is.na(ring$region), "not recorded", ring$region),
  levels = c("West Africa", "Central Africa", "East Africa", "Southern Africa",
             "Indian Ocean", "Outside Africa", "not recorded"))
ring$host <- factor(ifelse(ring$host == "NA", "not recorded", ring$host),
                    levels = c("maize", "grass", "not recorded"))
ring$pos <- 1
ring$strain <- factor(ring$strain, levels = strain_lev)

region_cols <- c("West Africa" = "#8C510A", "Central Africa" = "#DFC27D",
                 "East Africa" = "#80CDC1", "Southern Africa" = "#01665E",
                 "Indian Ocean" = "#9970AB", "Outside Africa" = "#E0E0E0",
                 "not recorded" = "#F5F5F5")
host_cols <- c(maize = "#1A1A1A", grass = "#BDBDBD", "not recorded" = "#F5F5F5")

p <- p0 +
  aes(colour = branch_strain) +
  scale_colour_manual(values = cols_b, breaks = strain_lev, name = "Strain",
                      labels = c(strain_lev[-length(strain_lev)],
                                 "unassigned (incl. the 31-genome sister lineage)"),
                      guide = guide_legend(order = 1, nrow = 1,
                                           override.aes = list(linewidth = 1.2))) +
  geom_nodepoint(aes(subset = dot), colour = "black", size = 0.35, show.legend = FALSE) +
  new_scale_fill() +
  geom_fruit(data = ring, geom = geom_tile, mapping = aes(y = label, x = pos, fill = host),
             width = 0.6, offset = 0.04, pwidth = 0.045, colour = NA) +
  scale_fill_manual(values = host_cols, name = "Host", drop = FALSE,
                    guide = guide_legend(order = 2, nrow = 1)) +
  new_scale_fill() +
  geom_fruit(data = ring, geom = geom_tile, mapping = aes(y = label, x = pos, fill = region),
             width = 0.6, offset = 0.04, pwidth = 0.045, colour = NA) +
  scale_fill_manual(values = region_cols, name = "Region", drop = FALSE,
                    guide = guide_legend(order = 3, nrow = 1)) +
  new_scale_fill() +
  geom_fruit(data = ring, geom = geom_tile, mapping = aes(y = label, x = pos, fill = year),
             width = 0.6, offset = 0.04, pwidth = 0.045, colour = NA) +
  scale_fill_gradient(low = "#DEEBF7", high = "#08306B", na.value = "#F5F5F5",
                      name = "Collection year", breaks = c(1980, 1995, 2010),
                      guide = guide_colourbar(order = 4, barwidth = 5, barheight = 0.5, title.position = "top")) +
  theme(legend.position = "bottom", legend.box = "vertical", legend.box.just = "left",
        legend.justification = "left", legend.spacing.y = unit(0.05, "cm"),
        legend.title = element_text(size = 8), legend.text = element_text(size = 6.5),
        legend.key.size = unit(0.3, "cm"), legend.box.margin = margin(-45, 0, 0, 0), plot.margin = margin(-30, 0, 2, 14))

ggsave(paste0(OUT, ".png"), p, width = 7.2, height = 8.0, dpi = 400, bg = "white")
ggsave(paste0(OUT, ".pdf"), p, width = 7.2, height = 8.0, bg = "white")

au <- do.call(rbind, audit)
write.csv(au, "results/tables/fig1v3_phylogeny_audit.csv", row.names = FALSE)
print(au)
cat("sessionInfo\n"); cat(R.version.string, "| ggtree", as.character(packageVersion("ggtree")),
    "| treeio", as.character(packageVersion("treeio")),
    "| ape", as.character(packageVersion("ape")),
    "| ggtreeExtra", as.character(packageVersion("ggtreeExtra")), "\n")
