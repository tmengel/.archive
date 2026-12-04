#!/bin/bash

### Set up the environment for the job ###
INSTALL_DIR=/sphenix/user/tmengel/AuAu-Dijets/skimmer/install
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.502
source $OPT_SPHENIX/bin/setup_local.sh $INSTALL_DIR

### Read input DST path ###
FILE="$1"
INFILE="/sphenix/tg/tg01/jets/tmengel/run2auau/08212025/ana502_2024p022_v001/minbias/dst_jet/${INFILE/CALOFITTING/JET}"
PRODTAG="ProdA_2024"
SKIMRUN=0
EVENTS=-1

echo "Run number: $RUNNUM"
echo "Data path: $DATPATH"
echo "Production: $PROD"
echo "Type: $TYPE"
echo "Input subdir: $IN"

INPATH="${DATPATH}/${PROD}/${TYPE}/${IN}"
LISTDIR="/sphenix/user/tmengel/AuAu-Dijets/skimmer/filelist"
INLIST="${LISTDIR}/${PROD}_${TYPE}_${RUNNUM}.list"
find $INPATH -maxdepth 1 -type f -name "DST_JET*${RUNNUM}*.root" | sort > $INLIST
DST_OUTDIR="${DATPATH}/${PROD}/${TYPE}/${IN}_run"
mkdir -p $DST_OUTDIR
ANA_OUTDIR="${DATPATH}/${PROD}/${TYPE}/ana_tree"
mkdir -p $ANA_OUTDIR

DST_OUT="${DST_OUTDIR}/DST_JET_run2auau_${TYPE}_${PROD}-000${RUNNUM}-00000.root"
ANA_OUT="${ANA_OUTDIR}/Ana_JET_run2auau_${TYPE}_${PROD}-000${RUNNUM}-00000.root"
PRODTAG="ProdA_2024"
DST_OUT=""
echo "Input DST list: $INLIST"
echo "Output DST: $DST_OUT"
echo "Output ANA: $ANA_OUT"
echo "CDB tag: $PRODTAG"

cd "/sphenix/user/tmengel/AuAu-Dijets/skimmer/macros"

root -b -l -q "Fun4All_AuAuJets_Skimmer_Pass2_Minbias.C(\"$INLIST\", \"$PRODTAG\", \"$ANA_OUT\", \"$DST_OUT\")"

ROOT_EXIT_CODE=$?
if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
    echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE"
    exit "$ROOT_EXIT_CODE"
else
    echo "ROOT macro executed successfully."
fi
