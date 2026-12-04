#!/bin/bash

runfile=$(pwd)/runlist_2024_grl.list
if [ ! -f "$runfile" ]; then
  echo "Run file $runfile not found!"
  exit 1
fi

runs=($(cat $runfile))
jobFile="$(pwd)/tree_skimmer.job"
if [ ! -f "$jobFile" ]; then
  echo "Job file $jobFile not found!"
  exit 1
fi

mkdir -p $(pwd)/{logs,lists}
listDir=$(pwd)/lists
logDir=$(pwd)/logs/skimmer
mkdir -p "$logDir"

cd $listDir || exit 1

for run in ${runs[@]}; do
    
    dstlist=dst_calofitting-000${run}.list
    if [ ! -f "$dstlist" ]; then
        CreateDstList.pl --dataset run2auau \
            --tag ana509_2024p022_v001 \
            DST_CALOFITTING \
            --run $run 
    fi    
    if [ ! -f "$dstlist" ]; then
        echo "Failed to create list for run $run"
        continue
    fi

    dstlist_path="$(pwd)/${dstlist}"
    
    inDir="/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/anatrees/${run}"
    outDir="/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/anatrees_dr04_clean/${run}"
    mkdir -p "$outDir"

    thisLogDir="${logDir}/${run}"
    mkdir -p "$thisLogDir"

    condor_submit $jobFile \
        -a runNum=$run \
        -a inDir="$inDir" \
        -a outDir="$outDir" 
done

