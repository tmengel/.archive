#!/bin/bash

### Set up the environment for the job ###
INSTALL_DIR=/sphenix/user/tmengel/AuAu-Dijets/install
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALL_DIR

### Read input file ###
file=$1
if [ -z "$file" ]; then
    echo "Usage: $0 <input_file>"
    exit 1
fi

# parse
path=$(dirname "$file")
base=$(basename "$file")
outputpath="${path}_flow"
mkdir -p "$outputpath"
outfile="$outputpath/${base/.root/_skimmed.root}"

cd /sphenix/user/tmengel/AuAu-Dijets/condor/flow_valid

root -l -q -b "FlowSkimmer.C(\"$file\", \"$outfile\")"

ROOT_EXIT_CODE=$?
if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
    echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE"
    exit "$ROOT_EXIT_CODE"
else
    echo "ROOT macro executed successfully."
fi


