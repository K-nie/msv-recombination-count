#!/bin/bash
: "${CLUSTER_HOME:?set CLUSTER_HOME to your own working directory on the submit host}"
# One RDP5CL analysis, run INSIDE an HTCondor job on an execute node.
#   run_rdp5cl.sh <tag> <path to input fasta> [timeout seconds]
#
# Each job builds its own Wine prefix and installs RDP5 into it, so no two jobs
# ever share a prefix. That costs about two minutes and removes the corruption
# risk of 41 jobs writing to one prefix on shared storage.
#
# No RDP5.ini is written. RDP5CL therefore runs on RDP5's built-in defaults,
# which the manual (section 10.5.1) states include "Sequences are circular":
# the linear example there has to be changed away from it. MSV is circular, so
# the default is the setting we want.
set -u
TAG=${1:?tag}; FASTA=${2:?fasta}; TMO=${3:-14400}
R=$CLUSTER_HOME/msv_rdp
W=${_CONDOR_SCRATCH_DIR:-/tmp}/rdp_$TAG
PFX=$W/prefix
RDPDIR="$PFX/drive_c/Program Files (x86)/RDP5"

echo "host: $(hostname)  tag: $TAG  start: $(date -Is)"
mkdir -p "$W" && cd "$W"
cp "$FASTA" "$W/$TAG.fasta"
md5sum "$W/$TAG.fasta"

cat > "$W/inner.sh" <<EOF
#!/bin/bash
export WINEPREFIX=$PFX WINEDEBUG=-all WINEDLLOVERRIDES="mscoree=d;mshtml=d"
wine --version
wineboot -i >/dev/null 2>&1; wineserver -w
wine $R/installer/RDP5.93Setup.exe /VERYSILENT /SUPPRESSMSGBOXES /NORESTART
echo "installer_exit=\$?"; wineserver -w
cd "$RDPDIR" || exit 9
ls RDP5CL.exe || exit 9
echo "--- ini before: \$(ls *.ini 2>/dev/null || echo none)"
echo "rdp5cl_start=\$(date -Is)"
timeout $TMO wine RDP5CL.exe -f$W/$TAG.fasta
echo "rdp5cl_exit=\$?"
echo "rdp5cl_end=\$(date -Is)"
wineserver -w
echo "--- ini after: \$(ls *.ini 2>/dev/null || echo none)"
EOF
chmod +x "$W/inner.sh"

/usr/bin/time -v apptainer exec --writable-tmpfs -B "$R:$R" -B "$W:$W" \
    "$R/wine.sif" xvfb-run -a "$W/inner.sh" 2>&1 | grep -v -E "libgcc_s|wine client error"

echo "--- files produced:"
find "$W" "$RDPDIR" -newer "$W/$TAG.fasta" -maxdepth 1 -type f \
     \( -name "*.csv" -o -name "*.rdp5" -o -name "*.ini" \) 2>/dev/null

OUT=$R/results/$TAG
mkdir -p "$OUT"
# Only files derived from THIS job's input. The RDP5 program directory ships
# its own HIV example outputs (test.csv, "Permutation test.csv", ...), and a
# wildcard over it copies those in beside the real results.
for f in "$W/$TAG.fasta".* "$RDPDIR/$TAG.fasta".* "$RDPDIR"/RDP5.ini "$RDPDIR"/RDP.ini; do
    [ -e "$f" ] && cp -p "$f" "$OUT/" 2>/dev/null
done
ls -la "$OUT"
echo "end: $(date -Is)"
