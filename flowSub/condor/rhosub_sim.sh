#!/bin/bash
# One jet30 pass2 segment through the two-path rho-subtraction comparison.
#   $1 = segment number (condor $(PROCESS))
#   $2 = output version tag
#   $3 = background method compared with rho: "rho" (DetermineTowerBackgroundv1, default)
#        or "iter" (traditional iterative HIJetReco chain)
#   $4 = rho eta weights: file (default), flat, strip, regional
#   $5 = 1 to rank DetermineTowerRho seeds by eta-flattened pT (default 0)

INSTALLDIR="/sphenix/user/tmengel/flowSub/install"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

macrodir="/sphenix/user/tmengel/flowSub/macros/hijing"
cd $macrodir || exit 1

SEGMENT="$1"
VERSIONTAG="$2"
if [ -z "$VERSIONTAG" ] || [ "$VERSIONTAG" = "UNSET" ]; then
    echo "Error: no version tag given -- refusing to run so an existing version is not overwritten"
    exit 1
fi
METHOD="${3:-rho}"
ETAW="${4:-file}"
SEEDFLAT="${5:-0}"
case "$METHOD" in
    rho)  MACRO="Fun4All_RhoSubDebug_Sim.C" ;;
    iter) MACRO="Fun4All_RhoSubDebug_Iter_Sim.C" ;;
    *)    echo "Error: unknown method '$METHOD' (use rho or iter)"; exit 1 ;;
esac

NEVENTS=-1
RUN_NUM=31
JETID=30

SEG5=$(printf "%05d" "$SEGMENT")

INDIR="/sphenix/tg/tg01/jets/tmengel/ppg14/sim_scaling/08_14_2026_v001/dsts/jet30_hijing/unsclaed"
INFILE="${INDIR}/DST_UNSCALED_jet${JETID}_hijing${RUN_NUM}_pass2-${SEG5}.root"

if [ ! -f "$INFILE" ]; then
    echo "Error: input file ${INFILE} does not exist"
    exit 1
fi

# rho and iterative jobs can share a version tag without overwriting each other
SAMPLEDIR="jet${JETID}"
[ "$METHOD" = "iter" ] && SAMPLEDIR="jet${JETID}_iter"
OUTBASE="/sphenix/tg/tg01/jets/tmengel/ppg14/rhosub_compare/${VERSIONTAG}/sim/${SAMPLEDIR}"
TREEDIR="${OUTBASE}/trees"
HISTDIR="${OUTBASE}/hists"
mkdir -p "$TREEDIR" "$HISTDIR"

TREEFILE="${TREEDIR}/TREE_RHOSUB_jet${JETID}_hijing${RUN_NUM}-${SEG5}.root"
HISTFILE="${HISTDIR}/HISTS_RHOSUB_jet${JETID}_hijing${RUN_NUM}-${SEG5}.root"

root -l -q -b "${MACRO}(${NEVENTS}, ${JETID}, \"${INFILE}\", \"${TREEFILE}\", \"${HISTFILE}\", ${RUN_NUM}, \"MDC2\", \"${ETAW}\", ${SEEDFLAT})"
EXITCODE=$?
if [ $EXITCODE -ne 0 ]; then
    echo "Error: ${EXITCODE} running ${MACRO} on segment ${SEGMENT}"
    exit $EXITCODE
fi

echo "Job completed successfully"
exit 0
