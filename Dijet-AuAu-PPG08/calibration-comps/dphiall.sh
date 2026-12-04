#!/bin/bash

infiles=(
    # "/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/dans_sim_trees/TREE_JET_v13_20_new_ProdA_2024-00000030_skim.root"
    "/sphenix/user/tmengel/AuAu-Dijets/condor_skim/datav5/2024_2035.root"
    # "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_ana502_2024p022_v001_newcalibv2/jet15_ana502_2024p022_v001_newcalibv2_134.root"    
    # "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_new_newcdbtag_v007_newcalibv2/jet15_new_newcdbtag_v007_newcalibv2_134.root"
    # "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_new_newcdbtag_v007_oldcalibv2/jet15_new_newcdbtag_v007_oldcalibv2_134.root"
)
outdir="/sphenix/user/tmengel/AuAu-Dijets/calibcomp/dPhi"
mkdir -p "$outdir"
outdirs=(
    # "new_sim"
    "data_2035"
    # "data_ana502_newcalib"
    # "data_new_new_pt1pt1"
    # "data_old_old_pt1pt1"
)
rootexe="dPhiAna.C"

for i in "${!infiles[@]}"; do
    infile="${infiles[i]}"
    outsubdir="${outdirs[i]}"
    outpath="${outdir}/${outsubdir}"
    mkdir -p "$outpath"
    outfile="$outpath/dPhiOutput.root"
    echo "Processing $infile -> $outfile"
    pngdir="$outpath/pngs"
    mkdir -p "$pngdir"
    
    root -l -q -b "$rootexe(\"$infile\", \"$outfile\", \"$pngdir\")"
    ROOT_EXIT_CODE=$?
    if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
        echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE for input file $infile"
        exit "$ROOT_EXIT_CODE"
    else
        echo "ROOT macro executed successfully for input file $infile."
    fi
done