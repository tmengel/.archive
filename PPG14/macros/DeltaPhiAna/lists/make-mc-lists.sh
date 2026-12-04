#!/bin/bash

runs=(31)
mylists="$(pwd)"
for j in 10 20 30; do
  samps=(skimmed_jet${j})
  #/sphenix/tg/tg01/jets/tmengel/mdc2/run31/scaled/skimmer_jet20
  datapath="/sphenix/tg/tg01/jets/tmengel/mdc2/run31/scaled/skimmer_jet${j}"

  for r in ${runs[@]}; do
    for s in ${samps[@]}; do
      d=${datapath}
      [[ -d "$d" ]] || {
        echo "Run directory $d is missing."
        continue
      }
      outdir="${mylists}/run${r}_${s}" 
      master="${outdir}/all.list"
      if [[ -d "$outdir" ]]; then
        rm -rf "$outdir"
      fi
      mkdir -p "$outdir"
      find "$d" -type f -name "*.root" | sort -u > "${master}"
      split -d -a 4 -l 100 \
        --additional-suffix=".list" \
        "${master}" \
        "${outdir}/run${r}_${s}-"
      rm -f "${master}"
    done 
  done

    
  for r in ${runs[@]}; do
    for s in ${samps[@]}; do
      # outdir="${mylists}/run${r}_${s}"
      outdir="${mylists}/run${r}_${s}" 
      mkdir -p "$outdir"
      master="${mylists}/run${r}_${s}_all.list"
      if [[ -f "$masterlist" ]]; then
        rm -f "$masterlist"
      fi
      touch "$master"
      find "$outdir" -type f -name "*.list" | sort -u > "$master"
      echo "Master list written to $master"
    done
  done


done
