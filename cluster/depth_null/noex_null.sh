#!/bin/bash
# True no-exchange null, to cluster/depth_null/STATISTIC_v2.md.
# scripts/34 UNCHANGED: one shared clonal history on the real dated tree,
# labels from threshold cuts, scenario C (rates tuned to 12 and 17 modules).
# Runs in batches until 2,000 draws hit exactly 12 and 17 modules.
set -euo pipefail
PY=$HOME/py_env/bin/python
echo "host: $(hostname)  start: $(date -Is)"
"$PY" -c "import sys,numpy,scipy,dendropy;print('python',sys.version.split()[0],'numpy',numpy.__version__,'scipy',scipy.__version__,'dendropy',dendropy.__version__)"
md5sum 34_threshold_depth_simulation.py 31_module_combination_theory.py msv_timetree.nex msv_935.aln.fasta
mkdir -p out
RETAINED=0; ATTEMPTED=0; BATCH=0
: > all_draws.csv
while [ "$RETAINED" -lt 2000 ] && [ "$ATTEMPTED" -lt 200000 ]; do
  BATCH=$((BATCH+1)); SEED=$((20261220 + 1000*BATCH))
  "$PY" 34_threshold_depth_simulation.py --tree msv_timetree.nex --aln msv_935.aln.fasta \
      --out out --reps 1200 --seed "$SEED" --procs 4 --rates "C=6.2e-5,9.0e-5" >> run.log 2>&1
  cat out/threshold_depth_simulation_replicates.csv >> all_draws.csv
  ATTEMPTED=$("$PY" - <<'PY2'
import csv
rows=[r for r in csv.reader(open('all_draws.csv')) if r and r[0]=='C']
print(len(rows))
PY2
)
  RETAINED=$("$PY" - <<'PY2'
import csv
n=0
for r in csv.reader(open('all_draws.csv')):
    if r and r[0]=='C':
        try:
            if int(float(r[2]))==12 and int(float(r[3]))==17: n+=1
        except (ValueError, IndexError): pass
print(n)
PY2
)
  echo "batch $BATCH seed $SEED: attempted $ATTEMPTED retained $RETAINED" >&2
done
echo "attempted $ATTEMPTED retained $RETAINED batches $BATCH"
echo "end: $(date -Is)"
