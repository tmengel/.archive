#!/bin/bash

### Set up the environment for the job ###
source /opt/sphenix/core/bin/sphenix_setup.sh -n new

# files=$(find "$dir" -type f -name "*.root")
# file=$(echo "$files" | head -n 1)
#last subdir is the run number
file=$1
# run=$(basename "$file")
# remove.root
# run=${run%.root}
# run=$(basename "$(dirname "$file")")
# get last part of path
outfile=$(basename "$file" _skimmed.root)_psi2.root

# run=$(basename "$file" | awk -F'[-.]' '{print $2}' | sed 's/^0*//')
# outfile=/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/mergedepres/${run}.root
# hadd -k -f "$outfile" ${files[@]}

cd /sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4
# root -l -q -b "EPRes.C($run)"
root -l -q -b "EPRes.C(\"$file\", \"$outfile\")"
ROOT_EXIT_CODE=$?
if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
    echo "ERROR: hadd execution failed with exit code $ROOT_EXIT_CODE"
    rm -f "$outfile"
    exit "$ROOT_EXIT_CODE"
else
    echo "Merged files successfully into $outfile"
fi


