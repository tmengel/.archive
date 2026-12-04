#!/bin/bash

INITIALDIR="/sphenix/user/tmengel/DeltaPhiAna/"
MYNAME="dphi"
JOBFILE="${INITIALDIR}/jobs/${MYNAME}.job"
mkdir -p "${INITIALDIR}/histos/rootfile"
mkdir -p "${INITIALDIR}/logs/${MYNAME}"
condor_submit "$JOBFILE" 




