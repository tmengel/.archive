#!/bin/bash

listdir="$(pwd)/lists_v5/hadded"
if [ ! -d "$listdir" ]; then
  echo "List directory $listdir not found!"
  exit 1
fi
logDirbase="$(pwd)/logs_hadd_v5"
mkdir -p "$logDirbase"

outDirBase="/sphenix/tg/tg01/jets/tmengel/mdc2/may29/hadded_v5"
mkdir -p "$outDirBase"

lists=(
  run31_jet10_may29_flow0_matched_v1_args.list
  run31_jet20_may29_flow0_matched_v1_args.list
  run31_jet30_may29_flow0_matched_v1_args.list
)

jobFile="$(pwd)/hadder.job"
if [ ! -f "$jobFile" ]; then
  echo "Job file $jobFile not found!"
  exit 1
fi

for l in "${lists[@]}"; do

  argFile="${listdir}/${l}"
  if [ ! -f "$argFile" ]; then
    echo "List file $argFile not found!"
    continue
  fi

  batch_name="${l%_args.list}"
  
  logDir="${logDirbase}/${batch_name}"
  mkdir -p "$logDir"
  
  outDir="${outDirBase}/${batch_name}"
  mkdir -p "$outDir"

  condor_submit $jobFile \
    -a argFile="$argFile" \
    -a outDir="$outDir" \
    -a batch_name="$batch_name" \
    -a condorDir="$logDir"

  
done