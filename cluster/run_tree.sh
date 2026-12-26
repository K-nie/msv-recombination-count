#!/usr/bin/env bash
# One IQ-TREE run on a full gene alignment. $1 is the gene name.
set -euo pipefail
GENE=$1
mkdir -p out
iqtree -s "inputs/${GENE}.fna" -m GTR+F+G4 -T "${OMP_NUM_THREADS:-4}" \
  --prefix "out/${GENE}" --quiet -redo
echo "done ${GENE}"
