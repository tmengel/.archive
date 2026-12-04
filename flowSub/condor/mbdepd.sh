#!/bin/bash
# MBD / sEPD / global vertex of one central run-31 HIJING G4Hits segment without central DST_MBD_EPD (segments >= 15000),
# through macros/embed/Fun4All_MbdEpdGlobal.C.   $1 = segment   $2 = output dir (default .../hijing_emb/mbdepd)
INSTALLDIR="/sphenix/user/tmengel/flowSub/install"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.15
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR
SEG="$1"; OUTDIR="${2:-/sphenix/tg/tg01/jets/tmengel/hijing_emb/mbdepd}"
[ -z "$SEG" ] && { echo "usage: mbdepd.sh <segment> [outdir]"; exit 1; }
mkdir -p "$OUTDIR"
OUTFILE="$OUTDIR/DST_MBD_EPD_GLOBAL_sHijing_0_20fm-0000000031-$(printf %06d "$SEG").root"
if [ -s "$OUTFILE" ]; then echo "$OUTFILE exists, nothing to do"; exit 0; fi
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$WORK" || exit 1
cp /sphenix/user/tmengel/flowSub/macros/embed/Fun4All_MbdEpdGlobal.C .
echo "==== $(date) host $(hostname) segment $SEG -> $OUTFILE"
/usr/bin/time -f "elapsed %e s, max RSS %M kB" root.exe -l -b -q "Fun4All_MbdEpdGlobal.C(0, ${SEG}, \"${WORK}/out.root\")" 2>&1
STATUS=${PIPESTATUS[0]}
if [ $STATUS -ne 0 ] || [ ! -s "$WORK/out.root" ]; then echo "Error: Fun4All exit $STATUS, no output"; rm -f "$WORK/out.root"; exit 1; fi
mv "$WORK/out.root" "$OUTFILE" && echo "Job completed successfully: $OUTFILE"
