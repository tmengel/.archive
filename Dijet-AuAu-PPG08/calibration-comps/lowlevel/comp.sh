#!/bin/bash

### Set up the environment for the job ###
INSTALL_DIR=/sphenix/user/tmengel/AuAu-Dijets/skimmer/install
source /opt/sphenix/core/bin/sphenix_setup.sh -n ana.502
source $OPT_SPHENIX/bin/setup_local.sh $INSTALL_DIR

### Read input DST path ###
run=$1

oldp="/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_new_newcdbtag_v007_oldcalibv3"
newp="/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_new_newcdbtag_v007_newcalibv3"
oldf="$oldp/$run.root"
newf="$newp/$run.root"
if [[ ! -f $oldf ]]; then
    echo "ERROR: Input file $oldf does not exist."
    exit 1
fi
if [[ ! -f $newf ]]; then
    echo "ERROR: Input file $newf does not exist."
    exit 1
fi


outoldp="/sphenix/user/tmengel/AuAu-Dijets/calibcomp/lowlevel/histfiles/old"
outnewp="/sphenix/user/tmengel/AuAu-Dijets/calibcomp/lowlevel/histfiles/new"
mkdir -p $outoldp
mkdir -p $outnewp
outold="$outoldp/$run.root"
outnew="$outnewp/$run.root"

cd "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/lowlevel"
root -l -q -b 'MakeHists.C("'$oldf'","'$outold'")'
ROOT_EXIT_CODE_OLD=$?
root -l -q -b 'MakeHists.C("'$newf'","'$outnew'")'
ROOT_EXIT_CODE=$?
if [[ $ROOT_EXIT_CODE -ne 0 ]]; then
    echo "ERROR: ROOT macro execution failed with exit code $ROOT_EXIT_CODE"
    exit "$ROOT_EXIT_CODE"
else
    if [[ $ROOT_EXIT_CODE_OLD -ne 0 ]]; then
       echo "ERROR: ROOT macro execution for old file failed with exit code $ROOT_EXIT_CODE_OLD"
       exit "$ROOT_EXIT_CODE_OLD"
    fi
    echo "ROOT macro executed successfully."
fi




