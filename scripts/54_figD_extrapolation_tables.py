#!/usr/bin/env python3
"""
Table for Figure D: the corrected event count K-hat as a function of the number of flagged children m,
under the two fitted occupancy models, holding the observed distinct count D fixed.

    python3 scripts/54_figD_extrapolation_tables.py [project_root]

Nothing is re-estimated. It inverts E[D | K, m] = D_obs with the SAME stored fitted parameters
(results/tables/detection_correction_fits.csv, 156 fitting replicates) through the functions in
scripts/27_detection_correction.py (mu_dirichlet, mu_dirichlet_fp, invert), on a grid m = 50..1000.
D_obs is the real screen's distinct count at m = 933 (66 exact signatures, 50 in 50-nt bins), taken from
detection_correction_inversion.csv. The fitting range of the simulations is m <= 300.
Writes results/tables/figD_extrapolation_m.csv (criterion, model, m, D_obs, K_hat, spurious_cm, in_fit_range)
       results/tables/figD_extrapolation_m_check.csv
Check: at m = 933 the grid value equals K_hat in detection_correction_inversion.csv within the table's
4-s.f. parameter rounding (relative tolerance 1.5%); the spurious term at 933 equals its
spurious_signatures_at_m column.
Not available and NOT drawn: a bootstrap band for m other than 933. Only the endpoints (K_hat_lo95/hi95 at
m = 933) were saved; the 150 bootstrap parameter vectors were not.
"""
import importlib.util, os, sys
import numpy as np, pandas as pd
root = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.path.abspath(
    os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
T = os.path.join(root, "results", "tables")
spec = importlib.util.spec_from_file_location("dc", os.path.join(root, "scripts", "27_detection_correction.py"))
dc = importlib.util.module_from_spec(spec); spec.loader.exec_module(dc)
parse = lambda s: [float(kv.split("=")[1]) for kv in s.split(";")]
fits = pd.read_csv(os.path.join(T, "detection_correction_fits.csv"))
inv = pd.read_csv(os.path.join(T, "detection_correction_inversion.csv"))
MODELS = {"dirichlet": dc.mu_dirichlet, "dirichlet_fp": dc.mu_dirichlet_fp}
rows, chk = [], []
for crit in ["signature_exact", "bp_bin_50nt"]:
    for model, f in MODELS.items():
        p = parse(fits[(fits.criterion == crit) & (fits.model == model)].params.iloc[0])
        r = inv[(inv.criterion == crit) & (inv.model == model)].iloc[0]
        D = float(r.detected_933)
        for m in list(range(50, 1001, 10)) + [933]:
            K = dc.invert(D, float(m), f, p)
            sp = float(np.exp(p[2]) * m) if model == "dirichlet_fp" else 0.0
            rows.append(dict(criterion=crit, model=model, m=m, D_obs=D, K_hat=K, spurious_cm=sp, in_fit_range=m <= 300))
        k933 = [x for x in rows if x["criterion"] == crit and x["model"] == model and x["m"] == 933][0]
        rel = abs(k933["K_hat"] - r.K_hat) / r.K_hat
        chk.append(dict(criterion=crit, model=model, K_hat_grid_933=round(k933["K_hat"], 2), K_hat_table=r.K_hat,
                        rel_diff=round(rel, 4), spurious_grid=round(k933["spurious_cm"], 1),
                        spurious_table=r.spurious_signatures_at_m, ok=bool(rel < 0.015 and abs(k933["spurious_cm"] - r.spurious_signatures_at_m) < 0.5)))
out = pd.DataFrame(rows).drop_duplicates(["criterion", "model", "m"]).sort_values(["criterion", "model", "m"])
out.to_csv(os.path.join(T, "figD_extrapolation_m.csv"), index=False)
c = pd.DataFrame(chk); c.to_csv(os.path.join(T, "figD_extrapolation_m_check.csv"), index=False)
print(c.to_string()); assert c.ok.all(), "grid does not reproduce the inversion table"
