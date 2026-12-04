#!/bin/bash

### Set up the environment for the job ###
INSTALL_DIR=/sphenix/user/tmengel/AuAu-Dijets/install
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.502
source $OPT_SPHENIX/bin/setup_local.sh $INSTALL_DIR

### Read input DST path ###
INFILE="$1"
OUTFILE="/sphenix/tg/tg01/jets/tmengel/run2auau/08212025/ana502_2024p022_v001/minbias/dst_jet/${INFILE/CALOFITTING/JET}"
PRODTAG="ProdA_2024"
SKIMRUN=0
EVENTS=-1
echo "Input file: $INFILE"
echo "Output file: $OUTFILE"
echo "CDB tag: $PRODTAG"
echo "Skim run: $SKIMRUN"
echo "Events to process: $EVENTS"


cd "/sphenix/user/tmengel/AuAu-Dijets/condor/ana502_2024p022_v001"

root -b -l -q "Fun4All_AuAuJets_Skimmer.C($EVENTS, \"$INFILE\", \"$OUTFILE\", \"$PRODTAG\", $SKIMRUN)"

ROOT_EXIT_CODE=$?
if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
    echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE"
    exit "$ROOT_EXIT_CODE"
else
    echo "ROOT macro executed successfully."
fi
