#!/bin/bash
# One chunk of the re-rotation 3SEQ screen, as an HTCondor job.
#
#   run_rerot.sh <tag> <first_child> <last_child>
#
# This repeats the published 933-genome screen on an alignment whose genomes
# were rotated to a second origin in mid-Rep, so that the junction sits far
# from both reported hotspots. Everything else -- binary, p-value table,
# chunking -- matches the original run, so a difference in the breakpoint
# distribution is attributable to the rotation and not to the method.
#
# Every parent is available to every chunk; only the children are split, which
# is how the original screen was chunked.
set -euo pipefail

TAG="$1"; B="$2"; E="$3"
ENVDIR="${MSV_3SEQ_ENV:?set MSV_3SEQ_ENV to the conda env holding 3seq}"
BIN="${ENVDIR}/bin/3seq"
PTABLE="${ENVDIR}/share/3seq/PVT.3SEQ.2017.700"
ALN="msv933_rot2000.aln.fasta"

echo "host  : $(hostname)"
echo "chunk : ${TAG}  children ${B}-${E}"
"${BIN}" -v 2>&1 | grep -i version || true
md5sum "${PTABLE}" | awk '{print "ptable md5:", $1}'
md5sum "${ALN}"    | awk '{print "aln md5   :", $1}'

mkdir -p "${TAG}"; cp "${ALN}" "${TAG}/"; cd "${TAG}"

# `yes` keeps writing after 3SEQ closes stdin and dies with SIGPIPE, which under
# pipefail would become the pipeline's status and make Condor retry a screen
# that actually worked. Only 3SEQ's own status says whether the screen ran.
set +e +o pipefail
# 3SEQ wants the value attached to the flag (-b0, not -b 0); spaced apart it
# prints a usage error and still exits 0, so the status alone cannot be trusted.
yes Y | "${BIN}" -full "${ALN}" -ptable "${PTABLE}" -id "${TAG}" -b${B} -e${E}
status="${PIPESTATUS[1]}"
set -e -o pipefail

[ "${status}" -ne 0 ] && { echo "3SEQ exited ${status}" >&2; exit "${status}"; }

# A usage error leaves no results behind while still exiting 0, so the
# screen counts as done only once its own output file is on disk.
if ! [ -s "${TAG}.3s.rec.csv" ]; then
    echo "no ${TAG}.3s.rec.csv written: the screen did not run" >&2; exit 3
fi
rm -f "${ALN}"
ls -la
