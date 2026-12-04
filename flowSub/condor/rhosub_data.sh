#!/bin/bash
# One data segment through the two-path rho-subtraction comparison.
#   $1 = DST_CALOFITTING file (condor $(file))
#   $2 = output version tag
#   $3 = number of input events to read (optional, default -1 = all)
#   $4 = rho eta weights: file (default), flat, strip, regional
#   $5 = 1 to rank DetermineTowerRho seeds by eta-flattened pT (default 0)

INSTALLDIR="/sphenix/user/tmengel/flowSub/install"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

macrodir="/sphenix/user/tmengel/flowSub/macros/data"
cd $macrodir || exit 1

CALO_DST="$1"
VERSIONTAG="$2"
if [ -z "$VERSIONTAG" ] || [ "$VERSIONTAG" = "UNSET" ]; then
    echo "Error: no version tag given -- refusing to run so an existing version is not overwritten"
    exit 1
fi
SEPD_DST="${CALO_DST/CALOFITTING/SEPD_RAW}"
ZDC_DST="${CALO_DST/CALOFITTING/ZDC_RAW}"

NEVENTS="${3:--1}"
ETAW="${4:-file}"
SEEDFLAT="${5:-0}"

# DST_CALOFITTING_..._v001-00054912-00003.root -> 00054912-00003
STEM="$(basename "$CALO_DST" .root)"
TAG="${STEM##*v001-}"
RUN="${TAG%%-*}"
RUN=$((10#$RUN))   # strip leading zeros so the output dir matches $(run_number)

OUTBASE="/sphenix/tg/tg01/jets/tmengel/ppg14/rhosub_compare/${VERSIONTAG}/data/${RUN}"
TREEDIR="${OUTBASE}/trees"
HISTDIR="${OUTBASE}/hists"
mkdir -p "$TREEDIR" "$HISTDIR"

TREEFILE="${TREEDIR}/TREE_RHOSUB_${TAG}.root"
HISTFILE="${HISTDIR}/HISTS_RHOSUB_${TAG}.root"

root -l -q -b "Fun4All_RhoSubDebug_Data.C(${NEVENTS}, \"${CALO_DST}\", \"${ZDC_DST}\", \"${SEPD_DST}\", \"${TREEFILE}\", \"${HISTFILE}\", \"newcdbtag\", -1, \"${ETAW}\", ${SEEDFLAT})"
EXITCODE=$?
if [ $EXITCODE -ne 0 ]; then
    echo "Error: ${EXITCODE} running Fun4All_RhoSubDebug_Data.C on ${CALO_DST}"
    exit $EXITCODE
fi

echo "Job completed successfully"
exit 0
