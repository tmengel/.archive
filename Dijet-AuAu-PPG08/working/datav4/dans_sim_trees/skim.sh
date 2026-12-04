#!/bin/bash

### Set up the environment for the job ###
INSTALL_DIR=/sphenix/user/tmengel/AuAu-Dijets/install
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALL_DIR

### Read input DST path ###
infile=$1
outfile=${infile/.root/_skim.root}
echo "Input file: $infile"
echo "Output file: $outfile"

cd "/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/dans_sim_trees"

root -b -l -q "Skimmer.C(\"$infile\", \"$outfile\")" 

ROOT_EXIT_CODE=$?
if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
    echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE"
    exit "$ROOT_EXIT_CODE"
else
    echo "ROOT macro executed successfully."
fi
