#!/bin/bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export INSTALLDIR="/sphenix/user/tmengel/PPG14//install"
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

idx=${1:--1}
echo "Running job index: $idx"
datadir="/sphenix/user/tmengel/PPG14/macros/rootfiles/skimmed"
outdir="/sphenix/user/tmengel/PPG14/macros/rootfiles/cleaned"
mkdir -p "$outdir"

files=(
    run2auau_ana509_2024p022_v001_grl_r03_skimmed.root
    run31_hijing_jet20_towerE_111_r03_skimmed.root
    run31_hijing_r03_skimmed.root
    run31_hijing_towerE_111_r03_skimmed.root
)

pTmin=8.0
eMin=0.0
zMin=100.0
jetR=0.3
apply_sumeT_outlier_cut=true
sumeT_sigma_thres=3.5
omit_n_reco_jet_sumeT=2

ijob=0
for file in "${files[@]}"; do
    # run everything if -1 is given, otherwise only run the job corresponding to the index
    if [[ $idx -ne -1 && $ijob -ne $idx ]]; then
        ((ijob++))
        continue
    fi 
    infile="$datadir/$file"
    outfile="$outdir/${file%.root}_pTmin_8GeV_eMin_0GeV_zMin_100cm_jetR03_outliersumeT_3p5sigma_omit2.root"
    root -l -b -q "clean_ttree.C(\"$infile\", \
    \"$outfile\", \
    $pTmin, $eMin, $zMin, $jetR, \
    $apply_sumeT_outlier_cut, $sumeT_sigma_thres, $omit_n_reco_jet_sumeT)"
    ((ijob++))
done