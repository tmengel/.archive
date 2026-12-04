#!/bin/bash

mylists="$(pwd)/run2auau"
mkdir -p "$mylists"

datapath="/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/anatrees/"
runlist="/sphenix/user/tmengel/DeltaPhiAna/lists/run2auau_grl.list"
runs=$(cat "$runlist" | sort -u)
nruns=$(echo "${runs}" | wc -l)
echo "Found $nruns run directories in $datapath"
mkdir -p "$mylists/masterlists"
mkdir -p "$mylists/splits"

for r in ${runs[@]}; do
  echo "Found run directory: $r"
  d=${datapath}/${r}
  [[ -d "$d" ]] || {
    echo "Run directory $d is missing."
    continue
  }
  outlist="${mylists}/${r}_all.list"
  if [[ -f "$outlist" ]]; then
    rm -f "$outlist"
  fi
  touch "$outlist"
  find "$d" -type f -name "*.root" | sort -u >> "${outlist}"
  nevents=$(wc -l < "${outlist}")
  echo "Wrote $nevents entries to $outlist"
  outdir="${mylists}/splits/${r}"
  if [[ -d "$outdir" ]]; then
    rm -rf "$outdir"
  fi
  mkdir -p "$outdir"
  split -d -a 4 -l 5 \
    --additional-suffix=".list" \
    "${outlist}" \
    "${outdir}/${r}-"

  mv "${outlist}" "${mylists}/masterlists/${r}.list"
done

mkdir -p "${mylists}/args"
runlist="${mylists}/args/runs.list"
if [[ -f "$runlist" ]]; then
  rm -f "$runlist"
fi
# create a run list just of the run numbers
touch "$runlist"
for r in ${runs[@]}; do
  echo "$r" >> "$runlist"
done
echo "Wrote run list to $runlist"
# make arg list for condor jobs
for r in ${runs[@]}; do
  outdir="${mylists}/splits/${r}"
  find "$outdir" -type f -name "*.list" | sort -u >> "${mylists}/args/${r}.list"
done


