#!/bin/bash

### Set up the environment for the job ###
INSTALL_DIR=/sphenix/user/tmengel/AuAu-Dijets/install
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALL_DIR

### Read input file ###
factor=$1
infile=$2
outfile=$3
confile="/sphenix/user/tmengel/AuAu-Dijets/condor/flow_valid/reflow/${4}"

cd /sphenix/user/tmengel/AuAu-Dijets/condor/flow_valid/reflow

root -l -q -b "FlowRotate.C(\"$infile\", \"$outfile\", $factor, \"$confile\")"
ROOT_EXIT_CODE=$?
if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
    echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE"
    exit "$ROOT_EXIT_CODE"
else
    echo "ROOT macro executed successfully."
fi


