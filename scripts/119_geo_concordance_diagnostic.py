#!/usr/bin/env python3
"""Do the exact-signature classes concentrate in countries?

A diagnostic, not a published result. It asks whether two genomes carrying
the same recombination signature are more often from the same country than
the sample's country composition alone would give. The null shuffles country
labels over the genomes that carry a class, which controls for the uneven
country counts but NOT for the clade structure those classes sit in. A
clade-block permutation on the dated tree, as Note S8 uses for the breakpoint
tests, is the control a published version needs.

Writes results/tables/geo_concordance_diagnostic.csv.
"""
import itertools
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
META = ROOT / "results/tables/table_s1_accessions.csv"
EVENTS = ROOT / "results/tables/event_clade_table_signature_exact.csv"
OUT = ROOT / "results/tables/geo_concordance_diagnostic.csv"
REPS, SEED = 2000, 7


def load():
    meta = pd.read_csv(META)
    # the strain column holds bare letters (A, B, F, unassigned), not MSV-A
    return (dict(zip(meta.accession, meta.country)),
            dict(zip(meta.accession, meta.strain)),
            pd.read_csv(EVENTS))


def classes(events, country, strain, keep_strain=None, drop=0):
    """Carrier accession lists, largest first, with `drop` largest removed."""
    out = []
    for _, row in events.iterrows():
        ids = [c.split("_")[0] for c in str(row.carriers).split(";") if c.strip()]
        ids = [i for i in ids if isinstance(country.get(i), str)]
        if keep_strain is not None:
            ids = [i for i in ids if strain.get(i) == keep_strain]
        if len(ids) >= 2:
            out.append(ids)
    out.sort(key=len, reverse=True)
    return out[drop:]


def concordance(cl, country, label):
    """Fraction of within-class carrier pairs from the same country, vs a null
    that shuffles the country labels over those same genomes."""
    if len(cl) < 3:
        return dict(stratum=label, classes=len(cl), genomes=np.nan, pairs=np.nan,
                    observed=np.nan, null_mean=np.nan, fold=np.nan, p_value=np.nan)
    genomes = sorted({i for ids in cl for i in ids})
    pos = {a: k for k, a in enumerate(genomes)}
    codes = pd.factorize(pd.Series([country[a] for a in genomes]))[0]
    pairs = np.concatenate([np.array(list(itertools.combinations([pos[i] for i in ids], 2)))
                            for ids in cl])
    a, b = pairs[:, 0], pairs[:, 1]
    observed = float((codes[a] == codes[b]).mean())
    rng = np.random.default_rng(SEED)
    null = np.empty(REPS)
    for k in range(REPS):
        perm = rng.permutation(codes)
        null[k] = (perm[a] == perm[b]).mean()
    return dict(stratum=label, classes=len(cl), genomes=len(genomes), pairs=len(pairs),
                observed=round(observed, 4), null_mean=round(float(null.mean()), 4),
                fold=round(observed / float(null.mean()), 3),
                p_value=round((int(np.sum(null >= observed)) + 1) / (REPS + 1), 5))


def main():
    country, strain, events = load()
    rows = []
    for label, kw in [("all classes", {}),
                      ("drop the largest class", dict(drop=1)),
                      ("drop the three largest", dict(drop=3)),
                      ("within strain A", dict(keep_strain="A")),
                      ("within strain A, drop largest", dict(keep_strain="A", drop=1)),
                      ("within strain B", dict(keep_strain="B"))]:
        rows.append(concordance(classes(events, country, strain, **kw), country, label))
    table = pd.DataFrame(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(OUT, index=False)
    print(table.to_string(index=False))
    print(f"\nwrote {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    sys.exit(main())
