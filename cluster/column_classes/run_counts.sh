#!/bin/bash
: "${CLUSTER_HOME:?set CLUSTER_HOME to your own working directory on the submit host}"
# One HTCondor job: the same column-class function over every simulated set.
# Counts variable / singleton / informative columns from A/C/G/T states only,
# gaps ignored, so the simulated sets and the real alignment are comparable.
set -euo pipefail
ENV=$CLUSTER_HOME/abc_reference/env
H=$CLUSTER_HOME
echo "host: $(hostname)  start: $(date -Is)"
"$ENV/bin/python" 109_column_classes.py --glob "$H/abc_reference/*/*.fasta" --label abc_reference --out abc_reference_counts.csv | tail -4
"$ENV/bin/python" 109_column_classes.py --glob "$H/msv_sim933/fasta/*.fasta" --label calibration_n933 --out calibration_counts.csv | tail -4
# the pilot grid again, this time writing alignments so the same function can read them
mkdir -p pilot_fasta
"$ENV/bin/python" s1_pilot.py --out s1_pilot_variation_rerun.csv --emit pilot_fasta
"$ENV/bin/python" 109_column_classes.py --glob "pilot_fasta/*.fasta" --label s1_pilot --out s1_pilot_counts.csv | tail -4
echo "end: $(date -Is)"
