#!/usr/bin/env bash
export USER="$(id -u -n)"
export LOGNAME=${USER}
export HOME=/sphenix/u/${LOGNAME}

source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export INSTALLDIR="/sphenix/user/tmengel/Dijet-AuAu-PPG08/sepd-calibration/install"
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR
echo "INSTALLDIR is $INSTALLDIR"


f4a_macro=${1}
input=${2}
output=${3}
output_tree=${4}
nEvents=${5}
dbtag=${6}
submitDir=${7}

# extract runnumber from file name
file=$(basename "$input")
IFS='-' read -r p1 p2 p3 <<< "$file"
run=$(echo "$p2" | sed 's/^0*//') # Remove leading zeros using sed
echo $PATH

if [[ ! -z "$_CONDOR_SCRATCH_DIR" && -d $_CONDOR_SCRATCH_DIR ]]
then
    cd $_CONDOR_SCRATCH_DIR
    getinputfiles.pl --filelist $input
    test -e "$input_calib" && cp -v "$input_calib" .
    ls -lah
    echo $PATH 
    ls DST*.root > test.list
else
    echo "condor scratch NOT set"
    exit -1
fi

# print the environment - needed for debugging
printenv

echo $PATH
mkdir -p "$run/hist" "$run/tree"

root -b -l -q "$f4a_macro(\"test.list\", $run, \"$run/hist/$output\", \"$run/tree/$output_tree\", $nEvents, \"$dbtag\")"

echo "All Done and Transferring Files Back"
cp -rv "$run" "$submitDir"

echo "Finished"
