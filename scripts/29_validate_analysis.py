#!/usr/bin/env python3
"""
Does the derived correction recover the truth? Applies each estimator to
fresh simulated screens whose true recombination count is known.

    python3 scripts/29_validate_analysis.py \
        --val results/tables/validation_n100.csv,results/tables/validation_n300.csv \
        --model results/tables/detection_correction_fits.csv \
        --out results/tables/detection_correction_validation.csv

Estimators compared, each applied to the same screen output:

  observed      the distinct-signature count, uncorrected
  chao1         the bias-corrected nonparametric richness estimator on the
                multiplicities (Chao 1984, 1987); a lower bound by
                construction
  model         the derived inversion: solve E[D|K,m] = D for K, with the
                splitting factor s and the share-evenness alpha taken from
                the fit to the OTHER simulated screens

Truth is `true_topology_changes`, the number of breakpoints at which the
sample's genealogy actually changes topology. Events that change no topology
cannot be detected by any method, so that is the right target; a fraction of
the topology changes are also undetectable in principle, because detection
needs mutations on the relevant branches, so every estimator here should be
read as estimating the detectable subset and the gap to truth is itself the
quantity of interest.
"""

import argparse
import csv
import importlib.util
import math

import numpy as np


def load_dc(path):
    spec = importlib.util.spec_from_file_location("dc", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--val", required=True, help="comma-separated validation CSVs")
    ap.add_argument("--dc-module", default="scripts/27_detection_correction.py")
    ap.add_argument("--model", default="dirichlet",
                    help="dirichlet or dirichlet_fp")
    ap.add_argument("--params", required=True,
                    help="criterion:s,log_alpha pairs, e.g. "
                         "bp_bin_50nt:0.9228,-1.346;signature_exact:1.071,-1.168")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    dc = load_dc(a.dc_module)
    params = {}
    for part in a.params.split(";"):
        crit, vals = part.split(":")
        params[crit] = [float(x) for x in vals.split(",")]

    rows = []
    for path in a.val.split(","):
        for r in csv.DictReader(open(path)):
            if r["status"] != "ok" or int(r["m"]) == 0:
                continue
            m = int(r["m"])
            for crit, col, mcol in [("bp_bin_50nt", "detected_bp_bin", "mult_bin"),
                                    ("signature_exact", "detected_bp_exact",
                                     "mult_exact")]:
                mult = [int(x) for x in r[mcol].split(";") if x]
                D = int(r[col])
                assert len(mult) == D, (len(mult), D)
                p = params[crit]
                mu_f = dc.MODELS[a.model][0]
                k_model = dc.invert(D, m, mu_f, p)
                rows.append({
                    "n": int(r["n"]), "rho_per_site": float(r["rho_per_site"]),
                    "replicate": int(r["replicate"]), "criterion": crit,
                    "true_topology_changes": int(r["true_topology_changes"]),
                    "true_re_events": int(r["true_re_events"]),
                    "m": m, "observed": D,
                    "singletons": sum(1 for x in mult if x == 1),
                    "doubletons": sum(1 for x in mult if x == 2),
                    "chao1": round(dc.chao1(mult), 1),
                    "model_name": a.model,
                    "model": round(k_model, 1),
                    "approximated_rows": int(r["approximated"]),
                })

    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    print("%-16s %5s %9s %6s %8s %8s %8s   %s" %
          ("criterion", "n", "rho", "true", "observed", "chao1", "model",
           "ratios to truth (obs / chao1 / model)"))
    keys = sorted({(r["criterion"], r["n"], r["rho_per_site"]) for r in rows})
    for crit, n, rho in keys:
        g = [r for r in rows if (r["criterion"], r["n"], r["rho_per_site"])
             == (crit, n, rho)]
        t = np.mean([r["true_topology_changes"] for r in g])
        o = np.mean([r["observed"] for r in g])
        c = np.mean([r["chao1"] for r in g])
        md = np.mean([r["model"] for r in g])
        print("%-16s %5d %9.1e %6.1f %8.2f %8.2f %8.2f   %.2f / %.2f / %.2f"
              % (crit, n, rho, t, o, c, md, o / t, c / t, md / t))
    print("\nwrote %s (%d rows)" % (a.out, len(rows)))


if __name__ == "__main__":
    main()
