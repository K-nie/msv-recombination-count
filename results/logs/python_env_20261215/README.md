# A pinned Python environment, and script 72 run at last (2026-12-15)

`scripts/72_simulator_audit.py` could not run on this machine: it imports
scripts/34, which imports scripts/31, which needs dendropy, and no environment
held dendropy together with numpy and scipy. The Python side of the project had
no specification at all, only whichever interpreter happened to have the right
packages.

`envs/python_analysis.yml` now pins it. Versions are the ones the existing
results were produced with, so a rebuild reproduces them: numpy 2.4.6,
scipy 1.17.1 and pandas 2.3.3 as used throughout, dendropy 5.1.3 as recorded in
notes/20 and notes/27.

    conda env create -f envs/python_analysis.yml
    conda run -n msv_py python -c "import dendropy; print(dendropy.__version__)"

Built 2026-12-15 (`env_create.log`). Versions in the built environment
(`versions.txt`): Python 3.11.18, numpy 2.4.6, scipy 1.17.1, pandas 2.3.3,
dendropy 5.1.3.

## Script 72 against its stored table

    ~/miniconda3/envs/msv_py/bin/python scripts/72_simulator_audit.py 20

Exit 0 in 15.6 s (`72_run.log`). Output `results/simulator_audit/ours.csv` is
**byte-identical** to the stored `results/tables/simulator_audit_scripts34.csv`
(md5 7d7602ae549428e0780bf468e0558248 for both), all 20 replicates and every
column. The simulator audit therefore reproduces exactly, two years of package
versions later, on a different machine from the one that produced it.

Script 73, the phangorn side of the same audit, reproduced byte-identically on
2026-12-14 (`results/logs/rerun_72_73_20261214/`). Both halves of the audit are
now reproducible from the repository.
