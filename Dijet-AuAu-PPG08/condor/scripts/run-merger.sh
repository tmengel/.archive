#!/bin/bash

### Set up the environment for the job ###
INSTALL_DIR=/sphenix/user/tmengel/AuAu-Dijets/install
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALL_DIR

### Read input DST path ###
file=$1
if [ -z "$file" ]; then
    echo "Usage: $0 <input_file>"
    exit 1
fi

outdir=/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/dataold/
mkdir -p "$outdir"
mkdir -p $outdir/randomcones


run=$(basename "$file" | awk -F'[-.]' '{print $2}' | sed 's/^0*//')
mkdir -p "$outdir/randomcones/$run"

cd /sphenix/user/tmengel/AuAu-Dijets/condor/macros
outfile=${file/.root/_skimmed.root}
root -l -q -b "EPRes.C(\"$file\", \"$outfile\")"

ROOT_EXIT_CODE=$?
if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
    echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE"
    exit "$ROOT_EXIT_CODE"
else
    echo "ROOT macro executed successfully."
fi


