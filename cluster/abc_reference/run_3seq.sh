#!/bin/bash
: "${CLUSTER_HOME:?set CLUSTER_HOME to your own working directory on the submit host}"
# One 3SEQ screen on one subsample, as an HTCondor job.
#
#   run_3seq.sh <tag>
#
# The job expects <tag>.fasta in its working directory (Condor transfers it)
# and writes everything into a <tag>/ directory, which is what comes back.
#
# The p-value table is named explicitly with -ptable rather than left to
# 3SEQ's per-user config file, so the job does not depend on any state in the
# home directory beyond the conda environment itself. `yes Y` answers 3SEQ's
# interactive confirmation of the table's memory footprint; without it the
# program waits on stdin forever instead of failing, which under Condor means
# a job that burns its wall-clock limit doing nothing.
set -euo pipefail

TAG="$1"
ENVDIR="${MSV_3SEQ_ENV:-$CLUSTER_HOME/msv_recomb/env}"
BIN="${ENVDIR}/bin/3seq"
PTABLE="${ENVDIR}/share/3seq/PVT.3SEQ.2017.700"

echo "host     : $(hostname)"
echo "tag      : ${TAG}"
echo "binary   : ${BIN}"
"${BIN}" -v 2>&1 | grep -i version || true
md5sum "${PTABLE}" | awk '{print "ptable md5:", $1}'
md5sum "${TAG}.fasta" | awk '{print "fasta md5 :", $1}'

mkdir -p "${TAG}"
cp "${TAG}.fasta" "${TAG}/"
cd "${TAG}"

# `yes` is still writing when 3SEQ has read the one answer it needs and closed
# its stdin, so `yes` dies with SIGPIPE (141). Under `pipefail` that became the
# status of the whole pipeline, so every *successful* screen exited 1 — and
# with `max_retries` in recomb.sub, Condor read a finished screen as a failure
# and re-queued it. Only 3SEQ's own status says whether the screen worked, so
# take it from PIPESTATUS with errexit and pipefail off for the one pipeline.
set +e +o pipefail
yes Y | "${BIN}" -full "${TAG}.fasta" -ptable "${PTABLE}" -id "${TAG}"
status="${PIPESTATUS[1]}"
set -e -o pipefail

if [ "${status}" -ne 0 ]; then
    echo "3SEQ exited ${status}" >&2
    exit "${status}"
fi

# The FASTA is reproducible from the seed in scripts/21_subsample_screen.py,
# so it is not worth transferring back.
rm -f "${TAG}.fasta"
ls -la
