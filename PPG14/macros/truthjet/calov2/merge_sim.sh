#!/bin/bash

source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export INSTALLDIR="/sphenix/user/tmengel/PPG14/install"
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

cd "/sphenix/user/tmengel/PPG14/macros/truthjet/calov2"
root -b -l -q merge_sim.C

EXITCODE=$?
if [[ $EXITCODE -ne 0 ]]; then
    echo "ERROR: Calibration execution failed with exit code $EXITCODE"
else
    echo "Calibration executed successfully."
fi
exit "$EXITCODE"


