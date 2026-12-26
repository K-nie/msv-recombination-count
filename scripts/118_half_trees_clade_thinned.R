#!/usr/bin/env Rscript
# 118: does the half-genome incongruence survive clade relatedness?
#
# The full comparison runs on 933 genomes of which 760 are MSV-A, and 277 of
# its 368 conflicting supported branches sit inside that one clade. That is
# close to MSV-A's share of the tips (81%), so the conflict is not concentrated
# there beyond what clade size predicts, but most of the evidence still comes
# from one group of closely related sequences. A reader is entitled to ask
# whether near-identical genomes are being resolved confidently on very little
# signal, and whether the result is an artefact of that.
#
# This thins the sample so that no two retained genomes are closer than THR
# patristic years on the dated tree. The retained set is then spread evenly
# over the TREE rather than over the sample, which is what accounting for
# relatedness has to mean here. Each half of each thinned alignment gets its
# own unconstrained ML tree and the two are put to the AU test again.
#
#   Rscript scripts/118_half_trees_clade_thinned.R <thr> <out_dir>
#
# Inputs : results/msv_timetree.nex (dated tree, for the distances)
#          data/processed/msv_935.aln.fasta
# Outputs: <out_dir>/thin<thr>_capsid.fasta, <out_dir>/thin<thr>_rep.fasta,
#          <out_dir>/thin<thr>_tips.csv
#
# R 4.4.2, ape 5.8-1. Seed fixed at 20261222.

suppressPackageStartupMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
THR <- if (length(args) >= 1) as.numeric(args[1]) else 150
OUT <- if (length(args) >= 2) args[2] else "."
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

# the dated tree, with its annotations stripped; branch lengths are years
nex <- readLines("results/msv_timetree.nex")
txt <- sub("^.*tree 1 = ", "", paste(nex, collapse = "\n"))
txt <- sub(";.*$", ";", gsub("\\[&[^]]*\\]", "", txt))
tr <- read.tree(text = txt)

D <- cophenetic(tr)
labs <- tr$tip.label
strain <- sapply(strsplit(labs, "_"), function(v) {
  m <- grep("^MSV[A-K]$", v, value = TRUE); if (length(m)) tail(m, 1) else "unassigned" })

set.seed(20261222)
ord <- sample(seq_along(labs))
keep <- integer(0)
for (i in ord) if (length(keep) == 0 || min(D[i, keep]) > THR) keep <- c(keep, i)
keep <- sort(keep)
cat(sprintf("threshold %g years -> %d tips\n", THR, length(keep)))
print(table(strain[keep]))

write.csv(data.frame(tip = labs[keep], strain = strain[keep]),
          file.path(OUT, sprintf("thin%g_tips.csv", THR)), row.names = FALSE)

# the two module halves, as 2.1 and 2.6 define them
aln <- read.FASTA("data/processed/msv_935.aln.fasta")
stopifnot(all(labs[keep] %in% names(aln)))
sub_aln <- as.matrix(aln[labs[keep]])
for (p in list(c("capsid", 173, 1229), c("rep", 1404, 2584))) {
  a <- as.integer(p[2]); b <- as.integer(p[3])
  write.FASTA(sub_aln[, a:b], file.path(OUT, sprintf("thin%g_%s.fasta", THR, p[1])))
  cat(sprintf("  %s: columns %d-%d, %d nt\n", p[1], a, b, b - a + 1))
}
