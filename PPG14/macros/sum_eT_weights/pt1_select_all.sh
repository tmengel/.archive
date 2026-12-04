#!/bin/bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export INSTALLDIR="/sphenix/user/tmengel/PPG14/install"
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

idx=${1:--1}
echo "Running job index: $idx"
datadir="/sphenix/user/tmengel/PPG14/macros/rootfiles/cleaned"
outdir="/sphenix/user/tmengel/PPG14/macros/rootfiles/pt1_selected"
mkdir -p "$outdir"

files=(
    run2auau_ana509_2024p022_v001_grl_r03_skimmed_pTmin_8GeV_eMin_0GeV_zMin_100cm_jetR03_outliersumeT_3p5sigma_omit2.root
    run31_hijing_jet20_towerE_111_r03_skimmed_pTmin_8GeV_eMin_0GeV_zMin_100cm_jetR03_outliersumeT_3p5sigma_omit2.root
    run31_hijing_r03_skimmed_pTmin_8GeV_eMin_0GeV_zMin_100cm_jetR03_outliersumeT_3p5sigma_omit2.root
    run31_hijing_towerE_111_r03_skimmed_pTmin_8GeV_eMin_0GeV_zMin_100cm_jetR03_outliersumeT_3p5sigma_omit2.root
)

pT1min=25.0
pT1max=1e6
ijob=0
for file in "${files[@]}"; do
    if [[ $idx -ne -1 && $ijob -ne $idx ]]; then
        ((ijob++))
        continue
    fi 
    infile="$datadir/$file"
    outfile="$outdir/pt1_25GeV_${file%.root}.root"
    root -l -b -q "pt1_select.C(\"$infile\", \
    \"$outfile\", \
    $pT1min, $pT1max)"
    ((ijob++))
done