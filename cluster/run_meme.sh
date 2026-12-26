#!/usr/bin/env bash
# One MEME run. $1 is the gene name; inputs arrive in the scratch directory.
set -euo pipefail
GENE=$1
mkdir -p out
hyphy LIBPATH=/usr/local/share/hyphy meme \
  --alignment "inputs/${GENE}.fna" \
  --tree "inputs/${GENE}.lab.nwk" \
  --branches Foreground \
  --output "out/${GENE}.meme.json"
echo "done ${GENE}"
