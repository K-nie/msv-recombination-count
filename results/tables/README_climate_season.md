# Climate and growing season against MSV genetic distance

What this answers, how to reproduce it, and what the numbers will and will not
carry. Companion to `README_geospatial.md`, which covers the clade-block null and
the isolation-by-distance estimate; this file covers only the climate and
growing-season work added on 2026-12-23.

## The question, and why the first version of it was weak

`scripts/123_climate_normals.py` and `scripts/124_geo_climate_partial_mantel.R`
tested 1981-2019 climate **normals** against genetic distance, holding geographic
distance. A normal is a property of the place. That test and the
isolation-by-distance test therefore ask close to the same question twice, which
is why it is reported in the manuscript as a control rather than a finding.

Two things a normal cannot carry were added here.

1. **The climate each genome actually experienced**, in its own collection year,
   and the **anomaly** of that year against the site's own normal. The anomaly is
   a within-site deviation, so by construction it carries no information about
   where the site sits, and a test on it is not the geographic test again.
2. **Growing-season variables from daily rainfall**: when the rains start, how
   long the season runs, how much falls inside it, and how often it is broken by
   a dry spell of a week or more. These set when maize is in the ground and when
   the leafhopper vector has a green host, so they are the agro-ecological
   variables the question names. They are defined on daily rainfall and cannot be
   recovered from monthly totals.

## Run order

```
python3 scripts/126_nasa_power_daily.py          # ~45 min, network bound
python3 scripts/131_validate_daily_cache.py      # must exit 0 before going on
python3 scripts/127_climate_year_matched.py      # seconds
python3 scripts/129_growing_season.py            # ~2 min
Rscript  scripts/128_climate_year_matched_mantel.R   # ~35 min
Rscript  scripts/130_growing_season_mantel.R         # ~45 min
Rscript  scripts/132_mrm_climate_season.R            # ~2 min
```

`scripts/131` exists because `scripts/126` writes each gzip in place and skips a
path that already exists. A download cut short would otherwise stay on disk and
be read as good. Run it after the fetch; delete what it names and refetch.

## Inputs and provenance

| Input | Source |
|---|---|
| `data/raw/climate/_daily/<lat>_<lon>.json.gz` | NASA POWER daily point API, community AG, PRECTOTCORR and T2M, 1981-01-01 to 2019-12-31, one file per distinct coordinate |
| `data/raw/climate/power_monthly.csv` | NASA POWER monthly, from `scripts/16_nasa_power.py` |
| `data/processed/msv_metadata.csv` | GenBank records: `lat_lon`, `year` |
| `results/msv_timetree.nex` | LSD2 dated tree |
| `results/tables/table_s1_accessions.csv` | strain labels, as bare letters (`A`, `B`, …), not `MSV-A` |

623 distinct coordinates serve 842 accessions. All 623 daily files parse, all
carry 14,244 days, and none carries the POWER fill value (`scripts/131`, exit 0).
The cache is 70 MB gzipped and is not committed.

## How onset and the season are defined

Onset follows Sivakumar (1988), *Agric. For. Meteorol.* 42:295-305,
doi:10.1016/0168-1923(88)90039-1: the first date after a fixed earliest date on
which rainfall over three consecutive days reaches 20 mm and no dry spell in the
following 30 days exceeds seven days.

Two deliberate deviations, both forced by the data source or the panel:

- **A dry day is set at under 1 mm.** Sivakumar's rule is written for rain-gauge
  records, where a dry day has no recorded rain. POWER returns a continuous
  model-corrected value, so exact zeros are rare and a literal reading would find
  a dry spell almost nowhere. 1 mm is the operational threshold the later
  reimplementations use.
- **The anchor is mirrored across the equator.** The paper anchors the search at
  1 May, calibrated on the southern Sahelian and Sudanian zones of West Africa.
  This panel reaches from the Sahel to South Africa, so northern sites search
  from 1 May and southern sites from 1 November, with the southern season carried
  into the following calendar year and labelled by the year the rains start.

Cessation is **not** Sivakumar's. It uses the rule applied alongside his onset in
the West African literature: the first day after 1 September (1 March in the
southern hemisphere) with no day of 5 mm or more in the following 20 days.

Onset is reported as **days after the anchor**, not as a calendar day of year. A
southern-hemisphere season beginning in January carries a day of year near 20 and
one beginning in November carries one near 320, so the calendar number jumps
across the new year and cannot be averaged. Days after the anchor is continuous
and is the same quantity in both hemispheres.

## What the season tables contain

`growing_season_site_year.csv`, 23,983 site-years. An onset was found in 22,239
of them (92.7%) and both an onset and a cessation in 21,954. Across the complete
seasons the median onset is 10 days after the anchor, the median season is 157
days and carries 841 mm, with one dry spell of a week or more. By hemisphere the
medians are 4 days / 177 days / 1,083 mm north and 16 days / 134 days / 606 mm
south.

`growing_season_per_accession.csv`, 842 accessions. 834 carry a site normal
(the median over that site's complete seasons) and 701 also carry the value for
their own sampling year, with the anomaly between them.

## Where these variables are weak, in numbers

- **The rule is unimodal.** 186 of the 623 sites, serving 253 of the 842
  accessions, sit within 5 degrees of the equator, where the year carries two
  rainy seasons and a single onset and cessation describe it badly.
- **The anchor saturates in wet zones.** In 33.1% of complete site-years the rule
  fires within three days of the anchor, which means the rains were already
  running when the search opened; 47.9% of those are equatorial sites. 183 of the
  842 accessions have a site-normal onset within three days of the anchor, so for
  roughly a fifth of the panel the onset variable carries little information.
- **A summer anchor fails in a winter-rainfall climate.** 31 sites return an onset
  in fewer than 20 of the 39 seasons. The Western Cape sites return one in as few
  as four, which is correct behaviour for that climate, not a defect in the data.
- **A few seasons run implausibly long.** 88 site-years (0.4%) exceed 300 days,
  where no 20-day dry window was found. No site has a median season over 300
  days, so this is noise in individual years rather than a systematic failure.

## Which test answers the question, and why MRM replaced the partial Mantel

The question has two covariates that matter at once: where a genome was sampled
and when. `vegan::mantel.partial` holds one. Each Mantel script here therefore
holds the single covariate that most threatens the variable it tests, which is
defensible but is not the test the question asks for:

- the sampling-year **value** and the site **normal** are properties of place, so
  geographic distance is held;
- the sampling-year **anomaly** is a within-site deviation, so the difference in
  collection year is held.

That choice is checked rather than assumed. Across all genomes the climate
anomaly correlates 0.011 with geographic distance, and 0.052 within strain A, so
it is orthogonal to place as intended.

`scripts/132` is the test that answers the question: multiple regression on
distance matrices (`ecodist::MRM`, rank-based to match the Spearman Mantels),
fitting every predictor at once and returning a coefficient for each with
permutation *P*-values over 999 permutations. Three models separate place from
time:

| model | predictors |
|---|---|
| place | `geo + clim_normal + season_normal` |
| time | `year + clim_anom + season_anom` |
| full | all six |

All three are fitted on one identical set of genomes, those carrying every
predictor, so the coefficients can be compared across models. Collinearity
between every pair of predictor matrices is written to
`mrm_climate_season_collinearity.csv` rather than assumed away.

## Quotable numbers

### Multiple regression on distance matrices (`mrm_climate_season.csv`)

Full model, all genomes carrying every predictor (690 on the tree), *R²* = 0.049,
model *P* = 0.001:

| term | coefficient | *P* |
|---|---|---|
| geographic distance | 0.119 | 0.001 |
| difference in collection year | 0.108 | 0.001 |
| climate normal | −0.062 | 0.009 |
| climate anomaly | 0.024 | 0.257 |
| growing-season normal | 0.117 | 0.001 |
| growing-season anomaly | 0.057 | 0.031 |

Full model within strain A (591 genomes), *R²* = 0.110:

| term | coefficient | *P* |
|---|---|---|
| geographic distance | 0.229 | 0.001 |
| difference in collection year | 0.166 | 0.001 |
| climate normal | 0.021 | 0.352 |
| climate anomaly | 0.072 | 0.002 |
| growing-season normal | −0.015 | 0.509 |
| growing-season anomaly | 0.029 | 0.251 |

**The reading.** Across all genomes the growing-season normal carries a
coefficient the size of geographic distance (0.117 against 0.119). Within strain
A it vanishes (−0.015, *P* = 0.51) while geography grows. The season variable is
therefore tracking strain identity across the panel, since the strains occupy
different parts of Africa, not an agro-ecological effect within a lineage. That
is the same conclusion the clade-block null reached by another route, and it is
why the across-panel coefficient must not be quoted on its own.

**Strain B is not interpretable and is reported only for completeness.** 39
genomes, and collinearity between predictor matrices reaches 0.86 (geographic
distance against the season normal) and 0.70 (climate normal against climate
anomaly). Its *R²* of 0.536 and its coefficients, including a climate-anomaly
term of −0.521, are what severe collinearity at small *n* produces.

Collinearity elsewhere is modest: across all genomes the largest pairwise
correlation is 0.332 (climate normal against season normal), and geographic
distance against the two anomalies is 0.026 and 0.013.

### Year-matched climate Mantel (`climate_year_matched_mantel.csv`)

Kept for comparison with the published work, which uses this family of test.
All genomes with climate (796):

| climate variable | covariate held | *r* | partial *r* | *P* |
|---|---|---|---|---|
| sampling-year value | geographic distance | 0.094 | 0.049 | 0.025 |
| sampling-year anomaly | difference in collection year | −0.032 | −0.047 | 0.990 |

Within strain A (639): value 0.173 → 0.110 (*P* = 0.005); anomaly 0.108 → 0.060
(*P* = 0.005). Within strain B (59): value 0.198 → −0.282 (*P* = 1.000); anomaly
0.158 → 0.113 (*P* = 0.005).

For reference, the 39-year normals in `geo_climate_partial_mantel.csv` gave a
partial *r* of 0.052 across all genomes and 0.115 within strain A. Testing the
climate each genome actually experienced, rather than a mean, does not change
that answer.

## Caveats that apply to everything here

- Every matrix is built on the same genomes whose relatedness the manuscript
  corrects for. These are associations, not effects of climate or the season on
  anything.
- `scripts/128` and `130` use 199 permutations, so the floor on their *P* is
  0.005 and a *P* at that floor must be reported as a floor, not as an exact
  value. `mantel.partial` recomputes a partial rank correlation over more than
  300,000 pairs at every permutation, and at 999 the strata did not finish inside
  40 minutes. `scripts/132` uses 999, which MRM completes in about two minutes.
- Climate is identical for every accession sharing a coordinate, because POWER is
  queried once per distinct site and fanned back out.
- The 1 mm dry-day threshold and the mirrored anchor are deviations from the
  published onset rule, stated above. A different threshold changes the onset
  values; `scripts/129` derives them from the cache, so a re-derivation needs no
  refetch.

## Software

| Tool | Version |
|---|---|
| Python | 3.11.18 (`~/miniconda3/envs/msv_py`) |
| numpy | 2.4.6 |
| pandas | 2.3.3 |
| R | 4.4.2 |
| ape | 5.8.1 |
| vegan | 2.7.5 |
| geosphere | 1.6.8 |
| ecodist | 2.1.3 |
| igraph | 2.3.3 (ecodist dependency) |

`ecodist` and `igraph` were added to the project library on 2026-12-23 as CRAN
binaries for this work. `install.packages` could not complete them through renv
while the project library is out of sync, so both were installed from the
downloaded `.tgz` with `R CMD INSTALL -l renv/library/...`.

## Reference

Sivakumar, M.V.K. (1988) Predicting rainy season potential from the onset of
rains in Southern Sahelian and Sudanian climatic zones of West Africa.
*Agricultural and Forest Meteorology* 42:295-305.
doi:10.1016/0168-1923(88)90039-1
