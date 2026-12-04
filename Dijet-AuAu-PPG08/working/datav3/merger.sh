#!/bin/bash

### Set up the environment for the job ###
source /opt/sphenix/core/bin/sphenix_setup.sh -n new

dir=$1
files=$(find "$dir" -type f -name "*.root")
file=$(echo "$files" | head -n 1)
#last subdir is the run number
run=$(basename "$(dirname "$file")")

# run=$(basename "$file" | awk -F'[-.]' '{print $2}' | sed 's/^0*//')
outfile=/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav3/merged/${run}.root
hadd -k -f "$outfile" ${files[@]}
ROOT_EXIT_CODE=$?
if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
    echo "ERROR: hadd execution failed with exit code $ROOT_EXIT_CODE"
    rm -f "$outfile"
    exit "$ROOT_EXIT_CODE"
else
    echo "Merged files successfully into $outfile"
fi


