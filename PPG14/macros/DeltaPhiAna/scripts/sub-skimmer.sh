#!/bin/bash

INITIALDIR="/sphenix/user/tmengel/DeltaPhiAna/"
MYNAME="skimmer"
JOBFILE="${INITIALDIR}/jobs/${MYNAME}.job"

for j in 10 20 30 ; do 

    ARGFILE="${INITIALDIR}/lists/run31_scaled_jet${j}_all.list"
    if [[ ! -f "$ARGFILE" ]]; then
        echo "ERROR: Argument file $ARGFILE does not exist. Skipping jet${j}."
        continue
    fi
    echo "Submitting jobs for jet${j} with argument file $ARGFILE"

    BATCH_NAME="${MYNAME}_jet${j}"

    LOG_DIR="${INITIALDIR}/logs/${BATCH_NAME}"
    mkdir -p "$LOG_DIR"

    OUTPUTDIR="/sphenix/tg/tg01/jets/tmengel/mdc2/run31/scaled/${BATCH_NAME}"
    mkdir -p "$OUTPUTDIR"

    condor_submit "$JOBFILE" \
        -a "initialDir=${INITIALDIR}" \
        -a "myName=${MYNAME}" \
        -a "batch_name=${BATCH_NAME}" \
        -a "argList=${ARGFILE}" \
        -a "outputDir=${OUTPUTDIR}" \
        -a "condorDir=${LOG_DIR}"
done

RUNLIST="${INITIALDIR}/lists/run2auau/args/runs.list"
if [[ ! -f "$RUNLIST" ]]; then
    echo "ERROR: Run list file $RUNLIST does not exist. Exiting."
    exit 1
fi
RUNS=$(cat "$RUNLIST")
for j in ${RUNS[@]}; do 

    ARGFILE="${INITIALDIR}/lists/run2auau/args/${j}.list"
    if [[ ! -f "$ARGFILE" ]]; then
        echo "ERROR: Argument file $ARGFILE does not exist. Skipping run ${j}."
        continue
    fi
    echo "Submitting jobs for run ${j} with argument file $ARGFILE"

    BATCH_NAME="${MYNAME}_${j}"

    LOG_DIR="${INITIALDIR}/logs/run2auau/${MYNAME}/${j}"
    mkdir -p "$LOG_DIR"

    OUTPUTDIR="/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/${MYNAME}/${j}"
    mkdir -p "$OUTPUTDIR"

    condor_submit "$JOBFILE" \
        -a "initialDir=${INITIALDIR}" \
        -a "myName=${MYNAME}" \
        -a "batch_name=${BATCH_NAME}" \
        -a "argList=${ARGFILE}" \
        -a "outputDir=${OUTPUTDIR}" \
        -a "condorDir=${LOG_DIR}"
done






