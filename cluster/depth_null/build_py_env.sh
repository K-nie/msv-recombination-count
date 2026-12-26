#!/bin/bash
# One HTCondor job: a Python environment on the cluster for scripts/34
# (numpy, scipy, dendropy via scripts/31). Versions pinned to the project's
# envs/python_analysis.yml so the cluster reproduces the Mac.
set -euo pipefail
echo "host: $(hostname)  start: $(date -Is)"
MM=$HOME/tools/bin/micromamba
export MAMBA_ROOT_PREFIX=$HOME/tools/mamba
"$MM" create -y -p "$HOME/py_env" -c conda-forge python=3.11.18 numpy=2.4.6 scipy=1.17.1 pip
"$HOME/py_env/bin/pip" install -q "DendroPy==5.1.3"
"$HOME/py_env/bin/python" -c "import sys,numpy,scipy,dendropy;print(sys.version.split()[0],'numpy',numpy.__version__,'scipy',scipy.__version__,'dendropy',dendropy.__version__)"
echo "end: $(date -Is)"
