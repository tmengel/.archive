#!/bin/bash

export INSTALLDIR="/sphenix/user/tmengel/DeltaPhiAna/install"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

MACRODIR="/sphenix/user/tmengel/DeltaPhiAna/macros"
cd "$MACRODIR"

echo "Calculating dphi histograms..." 

jobid="${1}"
root -l -q -b "calc_dphi.C(${jobid})"
EXITCODE=$?
if [[ $EXITCODE -ne 0 ]]; then
    echo "ERROR: calc_dphi execution failed with exit code $EXITCODE"
else
    echo "Executed successfully."
fi
exit "$EXITCODE"