#!/bin/bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export INSTALLDIR="/sphenix/user/tmengel/PPG14/install"
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

runnum="${1}"
cd "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03"
outfile="/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles_v2/${runnum}.root"
infile="/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/anatrees_dr03_merged/${runnum}/${runnum}.root"
if [ ! -f "$infile" ]; then
    echo "Error: Input file $infile does not exist."
    exit 1
fi
root -l -b -q "parse_file.C(\"$infile\", \"$outfile\")"
EXITCODE=$?
if [ $EXITCODE -ne 0 ]; then
    echo "Error: parse_file.C failed with exit code $EXITCODE"
    exit $EXITCODE
fi
echo "Execution completed successfully"
