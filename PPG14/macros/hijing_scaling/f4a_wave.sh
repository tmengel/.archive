#!/bin/bash

source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export INSTALLDIR="/sphenix/user/tmengel/PPG14/macros/hijing_scaling/install"
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

MACRODIR="/sphenix/user/tmengel/PPG14/macros/hijing_scaling/"

TODATE="june24"
OUTBASE="/sphenix/tg/tg01/jets/tmengel/mdc2/${TODATE}"
mkdir -p "$OUTBASE"

PROC="${1}"
NEVENTS=-1
RUN=31

PTJET=0
cd "$MACRODIR" || exit 1

if [ "$PTJET" -eq 0 ]; then
    sample_tag="mb"
else
    sample_tag="jet${PTJET}"
fi

scale_tag="no_noise_${TODATE}"
OUTDIR="${OUTBASE}/wavesim_run${RUN}_${sample_tag}_${scale_tag}"
mkdir -p "$OUTDIR"

OUTFILE="${OUTDIR}/$( [ $PTJET -eq 0 ] && echo "mb" || echo "jet${PTJET}" )-$(printf "%05d" $PROC).root"

root -l -b -q "Fun4All_WaveformSim.C(${NEVENTS}, ${RUN}, $PROC, \"$OUTFILE\")"
EXITCODE=$?
if [ $EXITCODE -ne 0 ]; then
    echo "Error: Fun4All_WaveformSim.C failed with exit code $EXITCODE"
    continue
fi
echo "All executions completed successfully"
