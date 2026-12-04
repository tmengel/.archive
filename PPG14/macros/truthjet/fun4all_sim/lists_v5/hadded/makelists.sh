#!/bin/bash

TODATE="may29"
SAMPLES=(
  run31_jet10_may29_flow0_matched_v1
  run31_jet20_may29_flow0_matched_v1
  run31_jet30_may29_flow0_matched_v1
)

DATBASE="/sphenix/tg/tg01/jets/tmengel/mdc2/${TODATE}/hadded_v5"

LISTDIR="$(pwd)"
mkdir -p "$LISTDIR"
for SAMPLE in "${SAMPLES[@]}"; do
  datadir="${DATBASE}/${SAMPLE}"
  if [[ ! -d "$datadir" ]]; then
    echo "Warning: Directory $datadir does not exist. Skipping."
    continue
  fi
  listdir="${LISTDIR}/${SAMPLE}"
  if [[ -d "$listdir" ]]; then
    rm -rf "$listdir"
  fi
  mkdir -p "$listdir"
  master="${listdir}/all.list"
  find "$datadir" -type f -name "*.root" | sort -u > "${master}"
  master="${LISTDIR}/${SAMPLE}_args.list"
  if [[ -f "$master" ]]; then
    rm -f "$master"
  fi
  touch "$master"
  find "$listdir" -type f -name "*.list" | sort -u > "$master"
  echo "Argument list for $SAMPLE written to $master"
done
