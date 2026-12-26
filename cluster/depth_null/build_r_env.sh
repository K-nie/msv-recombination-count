#!/bin/bash
# One HTCondor job: build an R environment on the cluster for the depth-only null.
# The cluster has no R on PATH and no module system, so the null of
# scripts/module_null_tree.R (ape::rTraitDisc) cannot run there as written.
# Nothing is installed outside ~/r_env.
set -euo pipefail
echo "host: $(hostname)  start: $(date -Is)"
MM=$HOME/tools/bin/micromamba
if [ ! -x "$MM" ]; then
  mkdir -p "$(dirname "$MM")"
  curl -sSL -o "$MM" https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-linux-64
  chmod +x "$MM"
fi
export MAMBA_ROOT_PREFIX=$HOME/tools/mamba
"$MM" create -y -p "$HOME/r_env" -c conda-forge r-base=4.4.2 r-ape r-phangorn
"$HOME/r_env/bin/Rscript" -e 'cat(R.version.string, "| ape", as.character(packageVersion("ape")), "| phangorn", as.character(packageVersion("phangorn")), "\n")'
echo "end: $(date -Is)"
