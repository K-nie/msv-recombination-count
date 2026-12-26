#!/bin/bash
: "${CLUSTER_HOME:?set CLUSTER_HOME to your own working directory on the submit host}"
# HTCondor job: copy the 40 simulated n=933 alignments to file names without a hyphen
# ("-" -> "m", e.g. s_d1_n933_r2e-06_0 -> s_d1_n933_r2em06_0). Content unchanged; the
# table records both md5s. Sources in ~/msv_sim933/fasta are read, never modified.
set -eu
R=$CLUSTER_HOME/msv_rdp
SRC=$CLUSTER_HOME/msv_sim933/fasta
OUT=$R/input/sim933_nohyphen
mkdir -p "$OUT"
T=$OUT/rename_table.tsv
printf 'old_name\tnew_name\tmd5_old\tmd5_new\n' > "$T"
: > $R/rdp_jobs_nohyphen.txt
for f in "$SRC"/s_d1_n933_r*.fasta; do
  old=$(basename "$f"); new=${old//-/m}
  cp -p "$f" "$OUT/$new"
  m1=$(md5sum < "$f" | cut -c1-32); m2=$(md5sum < "$OUT/$new" | cut -c1-32)
  [ "$m1" = "$m2" ] || { echo "md5 mismatch for $old" >&2; exit 1; }
  printf '%s\t%s\t%s\t%s\n' "$old" "$new" "$m1" "$m2" >> "$T"
  printf '%s %s\n' "${new%.fasta}" "$OUT/$new" >> $R/rdp_jobs_nohyphen.txt
done
echo "copied $(($(wc -l < "$T") - 1)) files on $(hostname)"
