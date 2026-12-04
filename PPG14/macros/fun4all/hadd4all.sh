#!/bin/bash

runfile=$(pwd)/runlist_2024_grl.list
if [ ! -f "$runfile" ]; then
  echo "Run file $runfile not found!"
  exit 1
fi

runs=($(cat $runfile))
jobFile="$(pwd)/hadder.job"
if [ ! -f "$jobFile" ]; then
  echo "Job file $jobFile not found!"
  exit 1
fi

mkdir -p $(pwd)/{logs,lists}
listDir=$(pwd)/lists/hadder
mkdir -p "$listDir"
logDir=$(pwd)/logs/hadder
mkdir -p "$logDir"

cd $listDir || exit 1
datadir="/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/anatrees_dr04_clean/"
for run in ${runs[@]}; do
    
    dstlist=new_anatree-000${run}.list
    if [ ! -f "$dstlist" ]; then
      find "${datadir}/${run}/" -type f -name "*.root" | sort -u > "${dstlist}"
    fi    
    if [ ! -f "$dstlist" ]; then
      echo "Failed to create list for run $run"
      # exit 1
      continue
    fi
    dstlist_path="$(pwd)/${dstlist}"
    
    outDir="/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/anatrees_dr04_merged/${run}"
    mkdir -p "$outDir"
    
    thisLogDir="${logDir}/${run}"
    mkdir -p "$thisLogDir"

    condor_submit $jobFile \
        -a runNum=$run \
        -a outDir="$outDir" \
        -a argFile="$dstlist_path" 

done