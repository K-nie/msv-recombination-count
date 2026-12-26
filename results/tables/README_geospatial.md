# The geospatial analysis

What it asks, how to reproduce it, and which numbers are safe to quote.

## The question

Carriers of one breakpoint signature class are sampled close together. Is that
geography, or is it the ancestry the rest of this manuscript corrects for?

The answer is ancestry. The geographic concentration does not survive a
permutation restricted to clades. That is the result this directory exists to
record, and it is a null.

A second, separate question has a positive answer: genomes sampled further apart
are more diverged, over the first few hundred kilometres. The two sit together
without contradiction. Geography structures the tree; the signature classes then
inherit that structure rather than adding to it.

## What was run, in order

| Step | Script | Output |
|---|---|---|
| Country-level concordance, a first look | `scripts/119_geo_concordance_diagnostic.py` | `geo_concordance_diagnostic.csv` |
| Great-circle separation against a free coordinate shuffle | `scripts/120_geo_distance_diagnostic.py` | `geo_distance_diagnostic.csv` |
| **The clade-block control** | `scripts/121_geo_clade_block.R` | `geo_clade_block_signature_exact.csv` |
| Patristic years against great-circle kilometres | `scripts/122_geo_mantel.R` | `geo_mantel.csv` |
| NASA POWER monthly pull reduced to normals | `scripts/123_climate_normals.py` | `climate_normals.csv` |
| Climate beyond distance | `scripts/124_geo_climate_partial_mantel.R` | `geo_climate_partial_mantel.csv` |
| Figure S7 | `scripts/125_figS7_geospatial.R` | `figures/final_v3/figS7_geospatial_final.{png,pdf}` |

Reproduce in that order:

```
Rscript scripts/121_geo_clade_block.R
Rscript scripts/122_geo_mantel.R
python3 scripts/123_climate_normals.py
Rscript scripts/124_geo_climate_partial_mantel.R
Rscript scripts/125_figS7_geospatial.R
```

## Inputs and their provenance

- `results/msv_timetree.nex`, the LSD2 dated tree, 933 tips, root depth 1,357.3
  years. `results/msv_timetree.nwk` is the same tree with branch lengths in
  substitutions per site. The two are related by a strictly constant factor of
  7,949.3 years per subs/site, a clock of 1.26 x 10^-4, with identical
  topologies, so a cut at a fraction of root depth gives the same clades from
  either file. `scripts/115` reads the newick; the scripts here read the nexus so
  that cut heights can be reported in years.
- `data/processed/msv_metadata.csv`, column `lat_lon`, parsed from the
  "12.34 N 5.67 E" form that GenBank records. 842 of 1,035 rows carry
  coordinates; 807 of the 933 analysed genomes do, at 621 distinct sites in
  22 countries. The wider file holds 842 accessions at 623 sites, so a count taken
  from it does not match the analysed subset.
- `results/tables/event_clade_table_signature_exact.csv` from `scripts/114`,
  which lists the carriers of each exact signature class.
- `results/tables/table_s1_accessions.csv` for the strain column. Note that this
  column holds bare letters, `A` and not `MSV-A`; filtering on `MSV-A` silently
  returns nothing.
- `data/raw/climate/power_monthly.csv` from `scripts/16_nasa_power.py`, monthly
  NASA POWER values for 1981 to 2019, 394,056 rows at 623 distinct coordinates,
  of which 621 carry a genome in the analysed set.
  The pull starts at 1981 because the API refuses earlier dates for these
  variables. `PRECTOTCORR` is in mm per day, confirmed against the raw values,
  which run from 0 to 37; a monthly total would run to the hundreds.

## The clade-block control, and which rows to read

`geo_clade_block_signature_exact.csv` sweeps the cut height. Each row permutes
coordinates only within the clades that the cut defines.

**Two rows carry no information.** At cuts of 1,317 and 1,344 years every genome
falls in a block of its own, `blocks_with_two_or_more` is 0, no permutation is
possible, and the reported ratio of 1.00 with P = 1 is forced by that rather
than measured. They are kept so the sweep is complete. Do not quote them.

**The shallow rows are weak.** Cuts from 271 to 1,086 years leave between two and
twelve blocks, so the null keeps nearly all the freedom of a free shuffle and
their ratios near 0.52 are close to the unrestricted result by construction.

**The informative row is the cut at 1,262 years**, which makes 222 blocks of
which 79 hold two or more genomes. There the ratio is 1.01 with P = 0.90. The
cut at 1,289 years, 644 blocks and 64 usable, gives 1.00 with P = 0.15. Both say
the same thing: once a genome can only take the coordinates of a close relative,
same-signature carriers are no closer than expected.

## Quotable numbers

| Claim | Value | Source |
|---|---|---|
| Genomes with coordinates, of 933 | 807, at 621 sites in 22 countries | `climate_normals.csv` |
| Within-signature median separation | 1,501 km | `geo_clade_block_...csv` |
| Free-shuffle null | 2,907 km, ratio 0.52 | same |
| Clade-block null at the 1,262-year cut | ratio 1.01, P = 0.90 | same |
| Patristic against great-circle, all genomes | r = 0.180, P = 0.001 | `geo_mantel.csv` |
| Same, within strain A | r = 0.267, P = 0.001 | same |
| Same, within strain B | r = 0.734, P = 0.001 | same |
| Genetic against climate, geography held, all | r = 0.052 | `geo_climate_partial_mantel.csv` |
| Same, within strain A | r = 0.115 | same |
| Same, within strain B | r = -0.346, P = 1 | same |
| Geographic against climate, all | r = 0.275 | same |

P = 0.001 is the floor at 999 permutations and should be written as such rather
than as an exact value. The partial Mantel of `scripts/124` runs 199
permutations, not 999, because `mantel.partial` recomputes a partial rank
correlation over more than 300,000 pairs at each one and the three strata did
not finish inside forty minutes at 999. Its floor is therefore 0.005. The
genetic against geographic column of that script reproduces `geo_mantel.csv`
exactly, which checks the two against each other.

## Caveats a reader should have

- The Mantel association is short-range. Within strain A the median patristic
  separation rises from 92 years for pairs at one site to 155 years by 400 km and
  then flattens, while the mean keeps climbing to 268 years, because the share of
  pairs drawn from different sublineages grows with distance. Describing it as
  isolation by distance without that qualifier overstates it.
- Removing the 0.14 % of pairs sampled at the same site leaves r at 0.265, so
  the correlation is not an artefact of repeat sampling at one point.
- Sampling is opportunistic. Kenya contributes 218 genomes and South Africa 170,
  while Chad, Benin, Mali, Burundi and Namibia contribute one each, so the map
  shows where people collected, not where the virus is.
- Climate adds little beyond distance. The partial correlation is about half the
  raw one, geography and climate are themselves correlated at 0.275, and the
  strain-B stratum reverses sign on 59 genomes. No independent climate
  association should be claimed from this.
- Both matrices are built on genomes whose relatedness is the subject of the
  correction, so every number here is an association and none is an effect.

## Software

R 4.4.2 with ape 5.8.1, vegan 2.7.5, geosphere 1.6.8, sf 1.1.1 (GEOS 3.14.1,
PROJ 9.5.1, GDAL 3.8.5), rnaturalearth 1.2.0, ggplot2 3.5.2, patchwork.
Python 3.11.18 with pandas 2.3.3. Seeds are fixed in each script: 20261222 for
the R scripts, 7 and 11 for the two Python diagnostics.
