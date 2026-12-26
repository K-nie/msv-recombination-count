#!/bin/bash
# Depth-only no-exchange null: >= 2,000 retained draws, to STATISTIC.md.
set -euo pipefail
R=$HOME/r_env/bin/Rscript
echo "host: $(hostname)  start: $(date -Is)"
"$R" -e 'cat(R.version.string, "| ape", as.character(packageVersion("ape")), "| phangorn", as.character(packageVersion("phangorn")), "\n")'
"$R" depth_null.R msv_timetree.nex depth_null 2000 400000
echo "end: $(date -Is)"
