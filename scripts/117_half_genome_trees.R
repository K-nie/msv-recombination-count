#!/usr/bin/env Rscript
# 117: do the two module halves share a genealogy?
#
# Equation (4) and the module test in 2.6 read the capsid side and the
# replication side against one tree. If the two halves carry genealogies that
# differ beyond sampling noise, that reading is the thing being tested rather
# than an assumption the analysis may lean on. This script compares an
# unconstrained ML tree from each half.
#
# The comparison is not a raw Robinson-Foulds count. On 933 tips most branches
# are short and weakly supported, and two trees from independent data will
# disagree on nearly all of them whatever the truth is, so an RF distance near
# its maximum says little. What matters is conflict between branches that both
# trees support: a split that one tree resolves at SH-aLRT 80 or better and
# the other contradicts at SH-aLRT 80 or better cannot be put down to noise.
#
#   Rscript scripts/117_half_genome_trees.R <capsid.treefile> <rep.treefile> [out_dir]
#
# Inputs : the two treefiles from the cluster run (IQ-TREE 3.1.4, GTR+G,
#          SH-aLRT 1000), node labels carrying SH-aLRT support
# Outputs: results/tables/half_genome_tree_comparison.csv
#          results/tables/half_genome_strain_clades.csv
#
# R 4.4.2, ape 5.8-1.

suppressPackageStartupMessages(library(ape))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("give the two treefiles")
f_cap <- args[1]; f_rep <- args[2]
out_dir <- if (length(args) >= 3) args[3] else "results/tables"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cap <- read.tree(f_cap)
rep_ <- read.tree(f_rep)
stopifnot(setequal(cap$tip.label, rep_$tip.label))
nt <- Ntip(cap)
cat(sprintf("capsid %d tips, replication %d tips\n", nt, Ntip(rep_)))

# ---- support-aware conflict
# prop.part gives each internal branch as the set of tips below it. Working in
# tip-index space keeps the two trees comparable after their tips are ordered
# the same way.
key_set <- function(phy, ref_labels) {
  phy <- root(phy, outgroup = ref_labels[1], resolve.root = TRUE)
  pp <- prop.part(phy)
  idx <- match(attr(pp, "labels"), ref_labels)
  sup <- suppressWarnings(as.numeric(phy$node.label))
  # prop.part's first element is the root split, which every tree shares
  list(splits = lapply(pp, function(v) sort(idx[v])), support = sup)
}

canon <- function(s, n) {           # a split and its complement are one branch
  other <- setdiff(seq_len(n), s)
  if (length(s) <= length(other)) paste(s, collapse = ",") else paste(other, collapse = ",")
}

labs <- cap$tip.label
A <- key_set(cap, labs); B <- key_set(rep_, labs)
Akey <- vapply(A$splits, canon, "", n = nt)
Bkey <- vapply(B$splits, canon, "", n = nt)
# prop.part returns one more element than there are node labels when the tree
# is rooted, so align lengths defensively
Asup <- A$support[seq_along(Akey)]; Bsup <- B$support[seq_along(Bkey)]

TH <- 80
shared <- intersect(Akey, Bkey)
a_strong <- Akey[!is.na(Asup) & Asup >= TH]
b_strong <- Bkey[!is.na(Bsup) & Bsup >= TH]

res <- data.frame(
  quantity = c("internal branches, capsid", "internal branches, replication",
               "branches in both trees", "branches supported >= 80, capsid",
               "branches supported >= 80, replication",
               "supported branches shared", "supported branches in conflict",
               "Robinson-Foulds (ape::dist.topo PH85)", "RF as a fraction of its maximum"),
  value = c(length(Akey), length(Bkey), length(shared),
            length(a_strong), length(b_strong),
            length(intersect(a_strong, b_strong)),
            length(setdiff(a_strong, Bkey)) + length(setdiff(b_strong, Akey)),
            round(as.numeric(dist.topo(cap, rep_, method = "PH85")), 1),
            round(as.numeric(dist.topo(cap, rep_, method = "PH85")) / (2 * (nt - 3)), 4))
)
print(res, row.names = FALSE)
write.csv(res, file.path(out_dir, "half_genome_tree_comparison.csv"), row.names = FALSE)

# ---- do the named strains hold in both halves?
strain_of <- function(x) {
  f <- strsplit(x, "_")
  vapply(f, function(v) { m <- grep("^MSV[A-K]$", v, value = TRUE)
                          if (length(m)) tail(m, 1) else NA_character_ }, "")
}
st <- strain_of(labs)
rows <- do.call(rbind, lapply(sort(unique(na.omit(st))), function(s) {
  tp <- labs[which(st == s)]
  if (length(tp) < 2) return(NULL)
  data.frame(strain = s, tips = length(tp),
             capsid_monophyletic = is.monophyletic(cap, tp),
             replication_monophyletic = is.monophyletic(rep_, tp))
}))
print(rows, row.names = FALSE)
write.csv(rows, file.path(out_dir, "half_genome_strain_clades.csv"), row.names = FALSE)
cat("\nwritten to", out_dir, "\n")
