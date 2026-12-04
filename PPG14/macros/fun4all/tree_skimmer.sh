#!/bin/bash

### Read input DST path ###
DSTINFILE="$1"
INDIR="$2"
OUTDIR="$3"

#!/bin/bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export INSTALLDIR="/sphenix/user/tmengel/PPG14/install"
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

INFILE="${INDIR}/${DSTINFILE/DST_CALOFITTING/AnaTree}"
OUTFILE="${OUTDIR}/${DSTINFILE/DST_CALOFITTING/AnaTree}"
echo "Processing $INFILE, output will be saved to $OUTFILE"
cd /sphenix/user/tmengel/PPG14/macros/fun4all || exit 1
root -l -b -q "eta_avg.C(\"$INFILE\", \"$OUTFILE\")"
EXITCODE=$?
if [ $EXITCODE -ne 0 ]; then
    echo "Error: Fun4All_Run2AuAu.C failed with exit code $EXITCODE"
    exit $EXITCODE
fi
echo "Execution completed successfully"
