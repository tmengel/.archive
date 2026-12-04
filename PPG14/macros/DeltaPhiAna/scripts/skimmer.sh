#!/bin/bash

export INSTALLDIR="/sphenix/user/tmengel/DeltaPhiAna/install"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

INLIST="$1"
OUTDIR="$2"
mkdir -p "$OUTDIR"

cd "/sphenix/user/tmengel/DeltaPhiAna/macros" 
echo "Processing input list: $INLIST"
root -b -l -q "Skimmer.C(\"$INLIST\", \"$OUTDIR\")"
EXITCODE=$?
if [[ $EXITCODE -ne 0 ]]; then
    echo "ERROR: Fun4All execution failed with exit code $EXITCODE"
else
    echo "Executed successfully."
fi
exit "$EXITCODE"









