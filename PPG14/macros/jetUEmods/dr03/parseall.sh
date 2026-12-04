#!/bin/bash
runs=$(cat /sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/runs.list)
echo "Total runs to process: $(echo "$runs" | wc -l)"

cd "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03"
failed_runs=()
for runnum in $runs; do
    echo "Processing run: $runnum"
    # runnum="${1}"

    outfile="/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles_v3/${runnum}.root"
    infile="/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/anatrees_dr03_merged/${runnum}/${runnum}.root"
    if [ ! -f "$infile" ]; then
        echo "Error: Input file $infile does not exist."
        failed_runs+=("$runnum")
        continue
    fi

    root -l -b -q "parse_file.C(\"$infile\", \"$outfile\")"
    EXITCODE=$?
    if [ $EXITCODE -ne 0 ]; then
        echo "Error: parse_file.C failed with exit code $EXITCODE"
        failed_runs+=("$runnum")
        continue
    fi
    echo "Execution completed successfully"

done

echo "Processing completed. Failed runs: ${#failed_runs[@]}"
if [ ${#failed_runs[@]} -gt 0 ]; then
    echo "Failed runs:"
    for run in "${failed_runs[@]}"; do
        echo "$run"
    done
fi
