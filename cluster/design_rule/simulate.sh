#!/bin/bash
: "${CLUSTER_HOME:?set CLUSTER_HOME to your own working directory on the submit host}"
# Re-simulate reference draws and write nested subsets (scripts/98), one core.
# Arguments: number of draws. Output: fasta_n/ (alignments, truth JSONs, tags.txt).
set -euo pipefail
ENV=$CLUSTER_HOME/abc_reference/env
echo "host: $(hostname)"; "$ENV/bin/python" -c "import msprime,tskit,numpy,sys;print(sys.version.split()[0],msprime.__version__,tskit.__version__,numpy.__version__)"
mkdir -p truth && tar xzf truth.tar.gz -C truth
"$ENV/bin/python" 98_design_subsample_sim.py --truth-dir truth --draws "$1" \
    --sizes 100 200 400 --emit fasta_n --seed 20261213
cp fasta_n/tags.txt tags.txt
