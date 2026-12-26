#!/usr/bin/env bash
# Rebuild the analysis tooling. The working session is wiped between sittings,
# so everything installed outside this project folder disappears; this script
# puts it back in one command.
#
#   bash scripts/setup_env.sh          # hyphy, iqtree, mafft
#   bash scripts/setup_env.sh figures  # adds the R stack for the figures
#
# Binaries land in $HOME/tools/envs/msv/bin. Add that to PATH:
#   export PATH=$HOME/tools/envs/msv/bin:$PATH
set -euo pipefail

ARCH=$(uname -m)
case "$ARCH" in
  aarch64|arm64) MM=micromamba-linux-aarch64 ;;
  x86_64)        MM=micromamba-linux-64 ;;
  *) echo "unknown architecture $ARCH" >&2; exit 1 ;;
esac

mkdir -p "$HOME/tools/bin"
if [ ! -x "$HOME/tools/bin/micromamba" ]; then
  curl -sSL -o "$HOME/tools/bin/micromamba" \
    "https://github.com/mamba-org/micromamba-releases/releases/latest/download/$MM"
  chmod +x "$HOME/tools/bin/micromamba"
fi
export MAMBA_ROOT_PREFIX="$HOME/tools/mamba"
MM_BIN="$HOME/tools/bin/micromamba"

"$MM_BIN" create -y -p "$HOME/tools/envs/msv" -c conda-forge -c bioconda \
  hyphy iqtree mafft

if [ "${1:-}" = "figures" ]; then
  # conda-forge serves these; CRAN and Bioconductor are refused by the network here
  "$MM_BIN" create -y -p "$HOME/tools/envs/msv-r" -c conda-forge -c bioconda \
    r-base bioconductor-ggtree r-phytools r-ggplot2 r-patchwork r-gggenes \
    r-maps r-ape r-phylolm
fi

"$HOME/tools/envs/msv/bin/hyphy" --version
"$HOME/tools/envs/msv/bin/iqtree" --version | head -1
echo
echo "export PATH=\$HOME/tools/envs/msv/bin:\$PATH"
