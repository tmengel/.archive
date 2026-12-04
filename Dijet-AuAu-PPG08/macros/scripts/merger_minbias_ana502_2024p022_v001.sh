#!/bin/bash

### Set up the environment for the job ###
INSTALL_DIR=/sphenix/user/tmengel/AuAu-Dijets/skimmer/install
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.502
source $OPT_SPHENIX/bin/setup_local.sh $INSTALL_DIR

### Read input DST path ###
FILE="$1"
INFILE="/sphenix/tg/tg01/jets/tmengel/run2auau/08212025/ana502_2024p022_v001/minbias/dst_jet/${FILE/CALOFITTING/JET}"
ANAOUT="/sphenix/tg/tg01/jets/tmengel/run2auau/08212025/ana502_2024p022_v001/minbias/ana_tree"
mkdir -p $ANAOUT
ANAFILE="${ANAOUT}/${FILE/DST_CALOFITTING/Ana_JET}"
PRODTAG="ProdA_2024"
DST_OUT=""

echo "Input DST: $INFILE"
echo "Output ANA: $ANAFILE"
echo "CDB tag: $PRODTAG"


cd "/sphenix/user/tmengel/AuAu-Dijets/skimmer/macros"

root -b -l -q "Fun4All_AuAuJets_Skimmer_Pass2_Minbias.C(\"$INLIST\", \"$PRODTAG\", \"$ANA_OUT\", \"$DST_OUT\")"

ROOT_EXIT_CODE=$?
if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
    echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE"
    exit "$ROOT_EXIT_CODE"
else
    echo "ROOT macro executed successfully."
fi
