#!/bin/bash
: "${CLUSTER_HOME:?set CLUSTER_HOME to your own working directory on the submit host}"
# Draw and simulate the ABC reference alignments (scripts/90), one core.
# Writes fasta/<tag>.fasta, fasta/<tag>.truth.json, fasta/tags.txt and
# draws_log.json into the job's working directory, which Condor returns.
set -euo pipefail
ENV=$CLUSTER_HOME/abc_reference/env
echo "host: $(hostname)"; "$ENV/bin/python" -c "import msprime,tskit,numpy,sys;print(sys.version.split()[0],msprime.__version__,tskit.__version__,numpy.__version__)"
"$ENV/bin/python" 90_abc_reference_sim.py --accept 300 --emit fasta --seed 20261212
cp fasta/tags.txt tags.txt
