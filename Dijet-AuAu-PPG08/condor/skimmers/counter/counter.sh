#!/bin/bash

### Set up the environment for the job ###
source /opt/sphenix/core/bin/sphenix_setup.sh -n new

file=$1
run=$(basename "$file" | awk -F'[-.]' '{print $2}' | sed 's/^0*//')
seg=$(basename "$file" | awk -F'[-.]' '{print $3}' | sed 's/^0*//')
outdir=/sphenix/user/tmengel/AuAu-Dijets/condor/macros/counts/${run}
mkdir -p "$outdir"
cd /sphenix/user/tmengel/AuAu-Dijets/condor/macros
root -l -q -b "Counter.C(\"/sphenix/user/tmengel/AuAu-Dijets/condor/macros/$file\", \"$outdir/${seg}.root\")"
ROOT_EXIT_CODE=$?
if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
    echo "ERROR: hadd execution failed with exit code $ROOT_EXIT_CODE"
    rm -f "$outfile"
    exit "$ROOT_EXIT_CODE"
else
    echo "Merged files successfully into $outfile"
fi


