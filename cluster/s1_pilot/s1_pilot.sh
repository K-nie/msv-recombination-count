#!/bin/bash
: "${CLUSTER_HOME:?set CLUSTER_HOME to your own working directory on the submit host}"
# S1 pilot, one HTCondor job: 40 simulation-only draws over the grid in PRIORS.md.
# No 3SEQ, so no p-value table and no AVX2 requirement.
set -euo pipefail
ENV=$CLUSTER_HOME/abc_reference/env
echo "host: $(hostname)  start: $(date -Is)"
"$ENV/bin/python" -c "import sys,msprime,tskit,numpy;print(sys.version.split()[0],msprime.__version__,tskit.__version__,numpy.__version__)"
"$ENV/bin/python" s1_pilot.py --out s1_pilot_variation.csv
echo "end: $(date -Is)"
