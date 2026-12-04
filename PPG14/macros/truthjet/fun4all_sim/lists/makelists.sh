#!/bin/bash
run=36
# samps=(
#   jet10_matched
#   jet20_matched
#   jet30_matched
#   jet10_scaled
#   jet20_scaled
#   jet30_scaled
# )
samps=(
  mb_matched
  mb_scaled
)
# datapaths=(
#   "/sphenix/tg/tg01/jets/tmengel/mdc2/run36/jet10_march6_matched/"
#   "/sphenix/tg/tg01/jets/tmengel/mdc2/run36/jet20_march6_matched/"
#   "/sphenix/tg/tg01/jets/tmengel/mdc2/run36/jet30_march6_matched/"
#   "/sphenix/tg/tg01/jets/tmengel/mdc2/run36/jet10_scaled_march6_matched/"
#   "/sphenix/tg/tg01/jets/tmengel/mdc2/run36/jet20_scaled_march6_matched/"
#   "/sphenix/tg/tg01/jets/tmengel/mdc2/run36/jet30_scaled_march6_matched/"
# )
datapaths=(
  "/sphenix/tg/tg01/jets/tmengel/mdc2/run36/mb_march6_matched/"
  "/sphenix/tg/tg01/jets/tmengel/mdc2/run36/mb_scaled_march6_matched/"
)
mylists="$(pwd)"

for i in "${!samps[@]}"; do
  s="${samps[$i]}"
  d="${datapaths[$i]}"
  r="${run}"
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
  split -d -a 3 -l 1000 \
    --additional-suffix=".list" \
    "${master}" \
    "${outdir}/run${r}_${s}-"
  rm -f "${master}"

  master="${mylists}/run${r}_${s}_args.list"
  if [[ -f "$masterlist" ]]; then
    rm -f "$masterlist"
  fi
  touch "$master"
  find "$outdir" -type f -name "*.list" | sort -u > "$master"
  echo "Master list written to $master"
done 

