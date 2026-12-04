#!/bin/bash
# A block of central MDC2 run-31 segments through Fun4All_UEComp_Sim.C (seeds, UE and v2 of the
# iterative, per-layer rho and CaloFlow methods), one ROOT process and one output tree per segment.
#   $1 = first segment of the block
#   $2 = output version tag
#   $3 = sample: mb, jet10, jet20, jet30 (default jet30)
#   $4 = segments in the block (default 1)
#   $5 = end of the whole range, exclusive (default: no limit); the last block stops there
#   $6 = HIJetReco do_flow of the nominal iterative chain (default 3 = sEPD)
# Inputs are found through FROG. A failed segment does not stop the others; the job exits
# non-zero at the end and lists them.

INSTALLDIR="/sphenix/user/tmengel/flowSub/install"
# pinned: the libraries in install/ and the first 1000 segments of v001_10092026 were built/run with new.15
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.15
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

macrodir="/sphenix/user/tmengel/flowSub/macros/hijing"
cd $macrodir || exit 1

FIRSTSEG="$1"
VERSIONTAG="$2"
if [ -z "$VERSIONTAG" ] || [ "$VERSIONTAG" = "UNSET" ]; then
    echo "Error: no version tag given -- refusing to run so an existing version is not overwritten"
    exit 1
fi
SAMPLE="${3:-jet30}"
NSEGJOB="${4:-1}"
ENDSEG="${5:-}"
ITERFLOW="${6:-3}"

case "$SAMPLE" in
    mb)    JETFLAG=-1 ;;
    jet10) JETFLAG=10 ;;
    jet20) JETFLAG=20 ;;
    jet30) JETFLAG=30 ;;
    *)     echo "Error: unknown sample '$SAMPLE' (mb, jet10, jet20, jet30)"; exit 1 ;;
esac
NEVENTS="${UECOMP_NEVENTS:--1}"   # all events; the env override is for quick tests

OUTDIR="/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/${VERSIONTAG}/${SAMPLE}"
mkdir -p "$OUTDIR"

LASTSEG=$((FIRSTSEG + NSEGJOB - 1))
if [ -n "$ENDSEG" ] && [ "$LASTSEG" -ge "$ENDSEG" ]; then
    LASTSEG=$((ENDSEG - 1))
fi
echo "${SAMPLE}, iterative do_flow ${ITERFLOW}: segments ${FIRSTSEG}-${LASTSEG}"

FAILED=()
for (( SEGMENT = FIRSTSEG; SEGMENT <= LASTSEG; SEGMENT++ )); do
    SEG5=$(printf "%05d" "$SEGMENT")
    OUTFILE="${OUTDIR}/TREE_UECOMP_${SAMPLE}-${SEG5}.root"
    echo "==== segment ${SEGMENT} -> ${OUTFILE}"
    SEGLOG=$(mktemp)
    root -l -q -b "Fun4All_UEComp_Sim.C(${NEVENTS}, ${SEGMENT}, ${JETFLAG}, \"${OUTFILE}\", ${ITERFLOW})" 2>&1 | tee "$SEGLOG"
    EXITCODE=${PIPESTATUS[0]}
    # FROG not finding an input is not an error for Fun4All: the macro exits 0 with an empty tree
    if grep -q "Could not open file" "$SEGLOG"; then
        echo "Error: an input DST of ${SAMPLE} segment ${SEGMENT} could not be opened; removing ${OUTFILE}"
        rm -f "$OUTFILE"
        EXITCODE=2
    fi
    rm -f "$SEGLOG"
    if [ $EXITCODE -ne 0 ]; then
        echo "Error: ${EXITCODE} running Fun4All_UEComp_Sim.C on ${SAMPLE} segment ${SEGMENT}"
        FAILED+=("$SEGMENT")
    else
        echo "Segment ${SEGMENT} completed successfully"
    fi
done

if [ ${#FAILED[@]} -gt 0 ]; then
    echo "Error: failed segments: ${FAILED[*]}"
    exit 1
fi
echo "Job completed successfully"
exit 0
