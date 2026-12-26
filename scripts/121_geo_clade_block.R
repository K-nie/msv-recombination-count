# Is the geographic concentration of a breakpoint signature more than its clade?
#
# Carriers of one exact breakpoint signature are sampled closer together than
# chance (scripts/120). That test permutes coordinates over all carriers, so it
# cannot separate geography from the clade structure the signatures sit in: a
# signature confined to one clade looks local whatever geography does, and that
# nesting is the pseudoreplication this manuscript exists to handle.
#
# This restricts the permutation to within clade blocks. The dated tree is cut at
# height h from the root; every lineage crossing the cut defines one clade, which
# partitions the 933 tips. A genome's coordinates may then be exchanged only with
# a genome in the same clade. The cut is swept, because the number of blocks, and
# so how much freedom the null keeps, depends on how deep it is. A shallow cut
# gives few large blocks and approaches the unrestricted null; a deep cut gives
# many small blocks and is the conservative end. Surviving the deep cuts is the
# claim worth making.
#
# The blocks follow scripts/115, which cuts results/msv_timetree.nwk. That file
# carries branch lengths in substitutions per site and the nexus carries years;
# they are one tree under a strict rescaling of 7,949.3 years per subs/site, a
# clock of 1.26e-4, with identical topologies, so a fractional cut gives the same
# clades from either. This script reads the nexus so the cut heights are in years.
#
# Inputs   results/msv_timetree.nex
#          results/tables/event_clade_table_signature_exact.csv  (scripts/114)
#          data/processed/msv_metadata.csv                       (lat_lon)
#          results/tables/table_s1_accessions.csv                (strain)
# Output   results/tables/geo_clade_block_signature_exact.csv
#
# Run      Rscript scripts/121_geo_clade_block.R

suppressPackageStartupMessages({
  library(ape)
  library(geosphere)
})

SEED <- 20261222
R_PERM <- 2000
FRACTIONS <- c(0.20, 0.35, 0.50, 0.65, 0.80, 0.90, 0.93, 0.95, 0.97, 0.99)

tr <- read.nexus("results/msv_timetree.nex")
ntip <- Ntip(tr)
acc_of_tip <- sub("_.*$", "", tr$tip.label)

meta <- read.csv("data/processed/msv_metadata.csv", stringsAsFactors = FALSE)
parse_ll <- function(s) {
  m <- regmatches(s, regexec("^\\s*([0-9.]+)\\s*([NS])\\s+([0-9.]+)\\s*([EW])\\s*$", s))[[1]]
  if (length(m) != 5) return(c(NA_real_, NA_real_))
  c(as.numeric(m[2]) * ifelse(m[3] == "N", 1, -1),
    as.numeric(m[4]) * ifelse(m[5] == "E", 1, -1))
}
ll <- t(vapply(meta$lat_lon, parse_ll, numeric(2)))
coord <- data.frame(accession = meta$accession, lat = ll[, 1], lon = ll[, 2],
                    stringsAsFactors = FALSE)
coord <- coord[!is.na(coord$lat), ]
lat_of <- setNames(coord$lat, coord$accession)
lon_of <- setNames(coord$lon, coord$accession)

ev <- read.csv("results/tables/event_clade_table_signature_exact.csv",
               stringsAsFactors = FALSE)

# ---- clade blocks at a cut, following scripts/115 ---------------------------
root_depth <- node.depth.edgelength(tr)
total_depth <- max(root_depth[seq_len(ntip)])
parent_of <- setNames(tr$edge[, 1], tr$edge[, 2])

blocks_at <- function(h) {
  # a node whose own depth is > h and whose parent's depth is <= h crosses the cut
  crosses <- which(root_depth > h &
                   root_depth[ifelse(is.na(parent_of[as.character(seq_along(root_depth))]),
                                     1, parent_of[as.character(seq_along(root_depth))])] <= h)
  # tips descending from each crossing node
  b <- rep(NA_integer_, ntip)
  for (k in seq_along(crosses)) {
    nd <- crosses[k]
    tips <- if (nd <= ntip) nd else which(acc_of_tip %in% acc_of_tip[
      extract.clade(tr, nd)$tip.label |> sub(pattern = "_.*$", replacement = "")])
    if (nd > ntip) tips <- match(extract.clade(tr, nd)$tip.label, tr$tip.label)
    b[tips] <- k
  }
  b[is.na(b)] <- -seq_len(sum(is.na(b)))   # anything uncovered is its own block
  b
}

# ---- the statistic ----------------------------------------------------------
carrier_pairs <- function() {
  out <- list()
  for (i in seq_len(nrow(ev))) {
    ids <- strsplit(as.character(ev$carriers[i]), ";")[[1]]
    ids <- sub("_.*$", "", trimws(ids))
    ids <- ids[ids %in% names(lat_of)]
    if (length(ids) >= 2) out[[length(out) + 1]] <- ids
  }
  out
}
cls <- carrier_pairs()
used <- sort(unique(unlist(cls)))
pos <- setNames(seq_along(used), used)
pr <- do.call(rbind, lapply(cls, function(ids) t(combn(pos[ids], 2))))
LA <- lat_of[used]; LO <- lon_of[used]

sep <- function(la, lo) median(distHaversine(cbind(lo[pr[, 1]], la[pr[, 1]]),
                                             cbind(lo[pr[, 2]], la[pr[, 2]])) / 1000)
observed <- sep(LA, LO)

set.seed(SEED)
rows <- list()
for (f in FRACTIONS) {
  h <- f * total_depth
  b <- blocks_at(h)
  blk_of <- setNames(b[match(used, acc_of_tip)], used)
  blk_of[is.na(blk_of)] <- -999
  idx_by_blk <- split(seq_along(used), blk_of)
  null <- numeric(R_PERM)
  for (r in seq_len(R_PERM)) {
    la <- LA; lo <- LO
    for (g in idx_by_blk) {
      if (length(g) > 1) { p <- sample(g); la[g] <- LA[p]; lo[g] <- LO[p] }
    }
    null[r] <- sep(la, lo)
  }
  rows[[length(rows) + 1]] <- data.frame(
    slice_fraction_of_root_depth = f,
    slice_years = round(h),
    blocks = length(idx_by_blk),
    blocks_with_two_or_more = sum(vapply(idx_by_blk, length, 1L) > 1),
    genomes = length(used),
    classes = length(cls),
    pairs = nrow(pr),
    median_km = round(observed),
    null_median_km = round(mean(null)),
    ratio = round(observed / mean(null), 3),
    p_value = round((sum(null <= observed) + 1) / (R_PERM + 1), 5))
}
res <- do.call(rbind, rows)
write.csv(res, "results/tables/geo_clade_block_signature_exact.csv", row.names = FALSE)
print(res, row.names = FALSE)
cat("\nwrote results/tables/geo_clade_block_signature_exact.csv\n")
