# Geographic concordance of recombination signature classes — diagnostic

## What this asks and why

Whether two genomes carrying the same exact breakpoint signature are more often
from the same country than the sample's own country composition would give by
chance. The question matters because the corrected event count for MSV depends
on population structure: the unstructured calibration gives 108 events and the
structured one 139, and the structure in that calibration is a ten-deme island
model, which is an abstraction. If the real structure is geographic, the deme
model has an observable counterpart. If it is not, the deme model is doing work
the data cannot vouch for.

**This is a diagnostic, not a publishable result.** See Caveats.

## Inputs

| File | What it supplies | Provenance |
|---|---|---|
| `results/tables/table_s1_accessions.csv` | `country` and `strain` per accession | GenBank metadata, built by `scripts/74_table_s1_accessions.py` |
| `results/tables/event_clade_table_signature_exact.csv` | the 66 exact-signature classes and their carrier accessions | `scripts/114_event_clade_table.py` |

Country is present for 847 of 933 genomes across 25 countries. Of the 66
classes, 37 have at least two carriers that carry a country, so 29 contribute
nothing: they are singletons, or their carriers lack a country.

The `strain` column holds bare letters (`A`, `B`, `F`, `unassigned`), not
`MSV-A`. A filter written against `MSV-A` matches nothing and silently returns
zero classes. This was checked against the file rather than assumed.

## Method

Statistic: the fraction of within-class carrier pairs drawn from the same
country, pooled over classes. Null: the country labels are permuted over the
same set of genomes, 2,000 times, seed 7. That holds the country counts and the
class sizes fixed and asks only whether the labels fall together more than
chance. `P` has a floor of 1/2,001 = 0.0005.

## Reproduce

```
~/miniconda3/envs/msv_py/bin/python3 scripts/119_geo_concordance_diagnostic.py
```

Writes `results/tables/geo_concordance_diagnostic.csv`. Runs in about a minute.

## Result

| Stratum | Classes | Genomes | Observed | Null | Fold | P |
|---|---|---|---|---|---|---|
| all classes | 37 | 819 | 0.330 | 0.131 | 2.52 | 0.0005 |
| drop the largest class | 36 | 616 | 0.455 | 0.140 | 3.26 | 0.0005 |
| drop the three largest | 34 | 406 | 0.374 | 0.159 | 2.35 | 0.0005 |
| within strain A | 12 | 671 | 0.322 | 0.133 | 2.43 | 0.0005 |
| within strain A, drop largest | 11 | 468 | 0.446 | 0.141 | 3.15 | 0.0005 |
| within strain B | 10 | 53 | 0.747 | 0.375 | 1.99 | 0.0005 |

### At the sampling point

`scripts/120_geo_distance_diagnostic.py`, great-circle separation of within-class
carrier pairs against a null that permutes the coordinates over the same genomes,
2,000 permutations, seed 11, one-sided for same-class carriers being closer.

| Stratum | Classes | Genomes | Median within-class | Null | Ratio | P |
|---|---|---|---|---|---|---|
| all classes | 36 | 779 | 1,499 km | 2,896 km | 0.52 | 0.0005 |
| drop the largest class | 35 | 587 | 682 km | 3,206 km | 0.21 | 0.0005 |
| drop the three largest | 33 | 384 | 1,120 km | 2,847 km | 0.39 | 0.0005 |
| within strain A | 12 | 644 | 1,526 km | 2,768 km | 0.55 | 0.0005 |
| within strain A, drop largest | 11 | 452 | 697 km | 3,132 km | 0.22 | 0.0005 |
| within strain B | 10 | 48 | 55 km | 2,467 km | 0.02 | 0.0005 |

Two genomes carrying the same signature are sampled about half as far apart as
chance gives, a fifth as far once the largest class is set aside, and in strain B
55 km apart against 2,467 km expected.

### At country resolution

Carriers of a signature are two to three times more often from one country than
the country composition alone gives. The effect is not one large class: it rises
when the largest is dropped. It holds inside strain A on its own, where
between-strain geography cannot produce it, and it appears again in strain B,
which is an independent set of 53 genomes.

## Caveats, in the order a reviewer would raise them

1. **The clade control is missing, and it is the one that matters.** Permuting
   labels within a strain is coarse, because strain A holds 760 of the 933
   genomes across the whole continent. Signature classes are nested in clades,
   which is the pseudoreplication the manuscript exists to handle, and a class
   confined to a Kenyan clade will look Kenyan whatever geography does. The
   control a published version needs is a clade-block permutation on the dated
   tree, as the same control applies to the breakpoint tests. Until that is run, this
   result is consistent with geographic structure and also consistent with
   clade structure that happens to be geographic.
2. **Deposit campaigns, not outbreaks.** 218 Kenyan and 170 South African
   genomes come from a small number of sequencing efforts. A class concentrated
   in one country can record which outbreak was sequenced rather than where the
   virus recombines. This is the sampling-convention problem the manuscript is
   about, applied to geography.
3. ~~**Country resolution only.** The records carry no coordinates.~~
   **Corrected 2026-12-22.** This was wrong. Table S1 exports country only, but
   `data/processed/msv_metadata.csv` carries `lat_lon` for 807 of the 933
   analysed genomes at 634 distinct sites, to five or six decimal places. The
   country test below is therefore the coarse version of a question that can be
   asked properly at the sampling point, which `scripts/120` now does.
4. **86 genomes carry no country** and drop out, non-randomly if older deposits
   are both less annotated and from particular countries.

## What already exists in this project

`scripts/16_nasa_power.py` fetched NASA POWER monthly climate for every distinct
sampling coordinate on 4 December: `data/raw/climate/power_monthly.csv`, 394,056
rows over 842 accessions, with T2M, T2M_MIN, T2M_MAX, PRECTOTCORR and RH2M for
1981 to 2019, and 623 cached sites. The window starts at 1981, not the 1979 the
brief asked for, because POWER's monthly collection begins then.

That data has never been joined to anything. `notes/07_cooccurrence.md` records
it as outstanding. `README_climate.md`, which `scripts/16` names, does not exist.
So the climate layer is fetched and unanalysed, and a geospatial section would be
writing the analysis rather than gathering the data.

## Status

Not used in the manuscript. Run on 2026-12-22 to decide whether a geospatial
section is worth adding.

## Versions

Python 3.11.18, pandas 2.3.3, numpy 2.4.6 (`~/miniconda3/envs/msv_py`).
