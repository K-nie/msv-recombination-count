# From counts of recombinant sequences to counts of recombination events

Code, derived tables and environments for the paper "A validated correction
from counts of recombinant sequences to counts of recombination events,
applied to maize streak virus".

A recombination screen reports recombinant **sequences**. An event inherited by
a clade is reported once for every member of that clade, and a rare event is
reported once or not at all, so the reported count is neither the number of
**events** nor a fixed fraction of it. This repository holds the method that
converts one into the other, its calibration against simulated histories in
which every event was recorded, and its application to 933 complete maize
streak virus genomes.

The manuscript, its figures and its supplementary document are not in this
repository.

## What is here

| Path | Contents |
|---|---|
| `scripts/` | Every analysis, numbered in run order. Python and R. |
| `data/processed/` | The 2,778-column alignment of 933 genomes, the genome metadata, and the representative set. |
| `results/` | The dated tree, the 3SEQ screen output, the simulated screens with their recorded event counts, and every derived table the paper reports. |
| `cluster/` | HTCondor submit files and driver scripts for the simulation and screening jobs. |
| `renv.lock`, `envs/`, `environment_msv_py.yml` | Pinned R and Python environments. |

Raw downloads (GenBank records, NASA POWER pulls, the 3SEQ p-value table) are
not held here. They are public, and the scripts that fetch them are in
`scripts/`.

File paths in the scripts and in the recorded tool logs were parameterised after
the runs to remove an account home directory, so a log's command line shows the
placeholder rather than the path the job was given.

## Reproducing the corrected count

Build the Python environment from `environment_msv_py.yml`, then from the
repository root:

```
python3 scripts/68_sim933_detection_correction.py \
    --sim results/tables/recomb_sim_truth.csv \
    --sim933 results/tables/recomb_sim933_truth.csv \
    --real-triplets results/recombination_full/msv933_3seq_triplets.csv \
    --out results/tables/detection_correction_n933
```

This fits the occupancy model of equations (1) and (2) to the 40 simulated
screens at n = 933, tests every model out of sample against the screens at
n <= 300, and inverts the selected model at the real screen's 65 breakpoint
signatures, giving 108 events with a 95% calibration interval of 80 to 141.
It writes `detection_correction_n933_fits.csv`, `..._oos.csv` and
`..._inversion.csv`, which are the sources of Tables 1, 4 and 5 of the paper.

Expect about half an hour of single-core CPU: 1,836 s wall on an Apple-silicon
Mac, almost all of it in the two bootstraps.

`scripts/65_fig6_threshold_depth_v4.R` draws the threshold-depth figure, which
is numbered as a main-text figure in the earlier version of the manuscript and
as Supplementary Figure S6 in the version submitted.

`scripts/27_detection_correction.py` is the same correction fitted to the 156
screens at n <= 300, and `scripts/92_abc_event_count.R` produces the estimate
of 139 that includes population structure, from
`results/tables/abc_reference.csv`.

Every script runs from the repository root and takes its inputs by relative
path. Each one opens with a docstring saying what it does, what it reads and
what it writes.

## Running the cluster jobs

`cluster/` holds the HTCondor submit files and driver scripts for the
simulation and screening jobs. They run on a submit host rather than here, and
the simulation and screening drivers expect `CLUSTER_HOME` in the environment,
set to your own working directory on that host, under which they look for
`msv_recomb/env`, `abc_reference/env` and the job inputs. Those drivers fail
immediately with a message naming the variable if it is unset. Two sets do not
take `CLUSTER_HOME`: the `depth_null` drivers build and use environments under
`$HOME`, and `rerotation/run_rerot.sh` takes `MSV_3SEQ_ENV`, which it guards the
same way. The `.sub` files take the same path and are edited rather than
parameterised. The 3SEQ jobs require AVX2 nodes.

HTCondor gives a job no environment unless the submit file asks for it, so the
twelve submit files whose wrapper reads `CLUSTER_HOME` carry
`getenv = CLUSTER_HOME`. Export the variable in the shell that submits, and pass
it to DAGMan explicitly:

```
export CLUSTER_HOME=<your working directory on the submit host>
condor_submit_dag -include_env CLUSTER_HOME <dag file>
```

The `-include_env` flag is not optional. `condor_submit_dag` runs DAGMan as a
scheduler job under its own environment filter, which excludes `CLUSTER_HOME`,
so DAGMan starts without it and every per-node submit then inherits a shell that
lacks it; the per-stage `getenv` lines are then left asking to inherit something
that is not there. Without both halves, each wrapper stops on its `CLUSTER_HOME`
guard.

This form was verified on the same scheduler on a separate submission, not on
these files. The twelve MSV submit files have not themselves been run since the
line was added, so the MSV recipe is not verified end to end.

## Applying the correction to another screen

The correction needs a screen's number of distinct event signatures, the number
of sequences the screen reported as recombinant, and simulated screens at the
same sample size with their true event counts recorded. The parameters fitted
here belong to 3SEQ in its one-best-triplet-per-sequence configuration at
m = 933 and do not transfer to another configuration, another sample size, or a
consensus of methods. `scripts/22_sim_recomb_truth.py` generates the
simulations and `scripts/27_detection_correction.py` fits and inverts the model.

## Simulated replicates

The 196 simulated ancestries are not stored. Each replicate's parameters, seed
and recorded event count are in `results/tables/recomb_sim_truth.csv` and
`results/tables/recomb_sim933_truth.csv`, from which the ancestries regenerate
exactly with `scripts/22_sim_recomb_truth.py`. That script imports msprime and
tskit, so it needs the simulation environment named under Software, not
`environment_msv_py.yml`.

## Software

3SEQ 1.8.0 (build 210224, with `PVT.3SEQ.2017.700`), MAFFT v7.526, IQ-TREE
3.1.4 with LSD2, RDP5CL 5.84, Python 3.11.18 as pinned in
`environment_msv_py.yml`, and R 4.4.2 under the pinned `renv`.

The simulation scripts additionally need msprime 1.4.5 and tskit 1.0.4, which
are **not** in `environment_msv_py.yml`. The simulated histories were produced
under a separate environment holding those two builds, and that environment is
not shipped here. Everything except the regeneration of the simulated
ancestries runs in the pinned environment above.

## Licence

MIT, in `LICENSE`. The derived tables are released under the same terms. The
GenBank sequences the analyses use are public records and are not covered by
it.
