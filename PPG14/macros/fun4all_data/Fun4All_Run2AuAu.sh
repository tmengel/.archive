#!/bin/bash

### Read input DST path ###
INFILE="$1"
OUTDIR="$2"

#!/bin/bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export INSTALLDIR="/sphenix/user/tmengel/PPG14/install"
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

OUTFILE="${OUTDIR}/${INFILE/DST/anatree_}"
echo "Processing $INFILE, output will be saved to $OUTFILE"
cd /sphenix/user/tmengel/PPG14/macros/fun4all || exit 1
root -l -b -q "Fun4All_Run2AuAu.C(-1, \"$INFILE\", \"$OUTFILE\")"
EXITCODE=$?
if [ $EXITCODE -ne 0 ]; then
    echo "Error: Fun4All_Run2AuAu.C failed with exit code $EXITCODE"
    exit $EXITCODE
fi
echo "Execution completed successfully"
