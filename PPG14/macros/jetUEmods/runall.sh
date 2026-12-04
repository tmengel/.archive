#!/bin/bash

overwrite=$1
files=(
    # "/sphenix/user/tmengel/JSTG-TF-03/macros/jetv2_reweight/calibs/calib_run2auau_preIS_2025_grl.root"
    # "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root"
    "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_03_grl_v2.root"
    # "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles/full_run31_jet20_scaled.root"
    # "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles/full_run31_jet20_matched.root"
)
outbase="$(pwd)/results"
mkdir -p "$outbase"
names=(
    # "calib_run2auau_preIS_2025_grl"
    # "dr_04_grl_v4"
    "dr_03_grl_v2_area"
    # "jet20_dr04_scaled"
    # "jet20_dr04"
)
for i in "${!files[@]}"; do
    
    infile="${files[i]}"
    name="${names[i]}"
    outdir="${outbase}/${name}"
    mkdir -p "$outdir"
    outfile="${outdir}/analyze_output.root"
    if [ ! -z "$overwrite" ]; then
        echo "Overwrite enabled, removing $outdir if it exists"
        root -l -b -q "analyze.C(-1, \"$infile\", \"$outdir\")"
    fi
    if [ -f "$outfile" ]; then
        echo "Running plot.C for $outfile, outputting to $outdir/plots"
        root -l -b -q "plot.C(\"$outfile\")"
    else
        echo "Running analyze.C for $infile, outputting to $outdir"
        root -l -b -q "analyze.C(-1, \"$infile\", \"$outdir\")"
        root -l -b -q "plot.C(\"$outfile\")"
    fi    
done