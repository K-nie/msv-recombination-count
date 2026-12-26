#!/usr/bin/env python3
"""
Fix the train/validation split for the per-n sample-size rule, BEFORE any fit.

The 300 screens of Condor 158086 are three nested subsets (n = 100, 200, 400)
of each of 100 reference draws. A draw's three subsets share an ancestry, so
they are not independent: the split is made by draw, and all three subsets of a
draw go to the same side. Two thirds of the draws train, one third validates.

The split is written once and committed before the rule is fitted
(results/tables/design_rule_split.csv: draw, side). Nothing here reads a
screen's result, so the split cannot be influenced by the data it will be
tested on.

    python scripts/103_design_rule_split.py
"""
import csv, glob, os, random

SEED = 20261215
FRACTION_TRAIN = 2 / 3

draws = sorted({os.path.basename(p.rstrip("/")).split("_n")[0]
                for p in glob.glob("results/design_rule/abc_*_n*/")})
assert len(draws) == 100, len(draws)

rng = random.Random(SEED)
shuffled = draws[:]            # sorted, so the shuffle is reproducible from the seed alone
rng.shuffle(shuffled)
cut = round(len(shuffled) * FRACTION_TRAIN)
side = {d: ("train" if i < cut else "validate") for i, d in enumerate(shuffled)}

rows = [{"draw": d, "side": side[d]} for d in draws]
with open("results/tables/design_rule_split.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["draw", "side"]); w.writeheader(); w.writerows(rows)

n_train = sum(v == "train" for v in side.values())
print(f"seed {SEED}, {len(draws)} draws: {n_train} train, {len(draws) - n_train} validate")
print("first five by file order:", [(r['draw'], r['side']) for r in rows[:5]])
print("wrote results/tables/design_rule_split.csv")
