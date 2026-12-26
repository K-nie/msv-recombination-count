#!/usr/bin/env bash
# Build the three gene trees, label the MSV-A stem on each, then run MEME.
# Run this on the submit host, in this directory:
#
#     bash run_all.sh
#
# It blocks until each stage finishes. Results end up in out/<gene>.meme.json.
set -euo pipefail
mkdir -p logs out

echo "stage 1: gene trees"
rm -f logs/trees.log
condor_submit trees.sub
condor_wait logs/trees.log
for g in CP MP RepA; do
  test -s "out/${g}.treefile" || { echo "missing out/${g}.treefile" >&2; exit 1; }
done

echo "stage 2: labelling the MSV-A stem"
for g in CP MP RepA; do
  python3 label_stem.py "out/${g}.treefile" A_accessions.txt "inputs/${g}.lab.nwk"
done

echo "stage 3: MEME"
rm -f logs/meme.log
condor_submit meme_full.sub
condor_wait logs/meme.log
ls -la out/*.meme.json
