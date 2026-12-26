#!/usr/bin/env python3
"""
S1 pilot: can any prior setting reach the real alignment's variation?

Runs the grid fixed in cluster/s1_pilot/PRIORS.md, committed before this ran.
Simulation only, no 3SEQ. Imports scripts/90's own model functions so the
demography, the sample sizes and the mutation step are the ones that built the
ABC reference table, with only the expansion fold, the site-rate shape and the
seed varying.

Variable columns are counted under BOTH conventions, from the written FASTA, so
the real alignment and the simulations are compared like for like:
  any_diff   a column holding more than one distinct character
  acgt       a column holding two or more distinct A/C/G/T states, gaps ignored
(no gaps or ambiguity codes arise in simulated data, so the two agree there;
they differ on the real alignment, which is the point of reporting both).

    python cluster/s1_pilot/s1_pilot.py --out s1_pilot_variation.csv
"""
import argparse, csv, importlib.util, sys
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent.parent
def _load(name, path):
    sp = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(sp); sys.modules[name] = m
    sp.loader.exec_module(m); return m
s90 = _load("s90", HERE / "90_abc_reference_sim.py")

FOLDS = [1.0, 10.0, 100.0, 1000.0]
SHAPES = [0.2, 0.5, 2.0, 50.0]
TARGET_DIV = 0.0664           # the real alignment's mean pairwise divergence
BASE_SEED = 20261215

def fixed(fold, shape):
    """The ABC prior's medians, with only fold and shape varied (PRIORS.md)."""
    return {"mig": 5e-4, "w0": 0.81, "fold": fold, "onset": 110.0,
            "shape": shape, "rho": 7e-6, "target_div": TARGET_DIV}

def variable_columns(mts, seed):
    rng = np.random.default_rng(seed)
    ref = "".join(rng.choice(list("ACGT"), int(mts.sequence_length)))
    cols = np.array([list(a) for a in mts.alignments(reference_sequence=ref)])
    any_diff = int(sum(len(set(cols[:, j])) > 1 for j in range(cols.shape[1])))
    acgt = int(sum(len(set(cols[:, j]) & set("ACGT")) >= 2 for j in range(cols.shape[1])))
    return any_diff, acgt

ap = argparse.ArgumentParser()
ap.add_argument("--out", required=True)
ap.add_argument("--emit", default=None)
a = ap.parse_args()

rows, i = [], 0
grid = [(f, s, rep) for rep in (0, 1) for f in FOLDS for s in SHAPES]
grid += [(10.0, 1.0, r) for r in range(8)]          # control at the prior medians
for fold, shape, rep in grid:
    i += 1
    seed = BASE_SEED + i
    p = fixed(fold, shape)
    mts, re_ev, topo, mu, per = s90.one(p, seed)
    div = float(mts.diversity(span_normalise=True))
    any_diff, acgt = variable_columns(mts, seed)
    if a.emit:
        from pathlib import Path as _P
        _P(a.emit).mkdir(parents=True, exist_ok=True)
        _rng = np.random.default_rng(seed)
        _ref = "".join(_rng.choice(list("ACGT"), int(mts.sequence_length)))
        with open(f"{a.emit}/pilot_{i:03d}_fold{fold:g}_shape{shape:g}.fasta", "w") as _fh:
            for _k, _aln in enumerate(mts.alignments(reference_sequence=_ref)):
                _fh.write(f">sim{_k:04d}\n{_aln}\n")
    rows.append({"draw": i, "expansion_fold": fold, "site_rate_shape": shape,
                 "replicate": rep, "seed": seed, "mu_per_site": f"{mu:.6e}",
                 "mean_pairwise_divergence": round(div, 5),
                 "variable_any_diff": any_diff, "variable_acgt": acgt,
                 "segregating_sites": int(mts.num_sites),
                 "true_topology_changes": topo})
    print(f"draw {i:3d} fold {fold:7.1f} shape {shape:5.1f} div {div:.4f} "
          f"variable {acgt:5d} (any {any_diff:5d}) K {topo}", flush=True)

with open(a.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
hi = max(r["variable_acgt"] for r in rows)
print(f"\nhighest variable-column count reached: {hi}   real alignment: 1806")
print("reaches the real point:" , any(r["variable_acgt"] >= 1806 and
      abs(r["mean_pairwise_divergence"] - TARGET_DIV) < 0.005 for r in rows))
print("wrote", a.out)
