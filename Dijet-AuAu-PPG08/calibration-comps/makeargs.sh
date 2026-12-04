#!/bin/bash

srcdirs=(
  "/sphenix/tg/tg01/jets/tmengel/run2auau/data_skimmed_ana"
  "/sphenix/tg/tg01/jets/tmengel/run2auau/08212025/ana502_2024p022_v001/jet15/ana_tree"
  "/sphenix/tg/tg01/jets/tmengel/run2auau/08212025/new_newcdbtag_v007/jet15/ana_tree"
)
names=(
  "jet15_new_newcdbtag_v007_oldcalib"
  "jet15_ana502_2024p022_v001_newcalib"
  "jet15_new_newcdbtag_v007_newcalib"
)
wildcards=(
  "DST_SKIMMED"
  "Ana_JET"
  "Ana_JET"
)

filelistdir="/sphenix/user/tmengel/AuAu-Dijets/calibcomp/filelists"
grl="/sphenix/user/tmengel/AuAu-Dijets/calibcomp/filelists/run2auau_grl.list"

mkdir -p "$filelistdir"
files=()
for i in "${!srcdirs[@]}"; do
  d="${srcdirs[i]}"
  n="${names[i]}"
  w="${wildcards[i]}"
  out="${filelistdir}/${n}.list"

  [[ -d "$d" ]] || { echo "WARN: dir not found: $d" >&2; : > "$out"; continue; }

  echo "Creating $out from $d with wildcard ${w}*"
  awk -v d="$d" -v w="$w" '{printf "%s/%s*-%08d-*.root\n", d, w, $1}' "$grl" \
  | xargs -r -I{} bash -c 'ls -1 {} 2>/dev/null' \
  | sort -u > "$out"
    files+=("$out")
done

argsfile="/sphenix/user/tmengel/AuAu-Dijets/calibcomp/args.list"
> "$argsfile"
for i in "${!files[@]}"; do
    f="${files[i]}"
    n="${names[i]}"
    outdir="/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/${n}"
    mkdir -p "$outdir"
    [[ -s "$f" ]] || { echo "WARN: empty list: $f" >&2; continue; }

    while read -r infile; do
        base=$(basename "$infile")
        runnum=$(awk -F'-' '{print $2}' <<< "$base")
        runnum=${runnum%.root}
        runnum=${runnum#000} # remove leading zeros

        outfile="${outdir}/${runnum}.root"
        echo "$infile, $outfile" >> "$argsfile"
    done < "$f"
done