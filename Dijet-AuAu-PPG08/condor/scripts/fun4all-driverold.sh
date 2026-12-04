#!/bin/bash

### Set up the environment for the job ###
INSTALL_DIR=/sphenix/user/tmengel/AuAu-Dijets/installold
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALL_DIR

### Read input DST path ###
SEG=$3
JETID=$2
RUN=$1
OUTFILE=$4
PROD=$5

if [[ -z "$SEG" || -z "$JETID" || -z "$RUN" || -z "$OUTFILE" || -z "$PROD" ]]; then
    echo "Usage: $0 <SEG> <JETID> <RUN> <OUTFILE> <PROD>"
    exit 1
fi

cd "/sphenix/user/tmengel/AuAu-Dijets/macros"

root -b -l -q "Fun4All_AuAuJets_old.C(-1, $SEG, $RUN, $JETID, \"$OUTFILE\", \"$PROD\")" 

ROOT_EXIT_CODE=$?
if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
    echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE"
    exit "$ROOT_EXIT_CODE"
else
    echo "ROOT macro executed successfully."
fi
