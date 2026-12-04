#!/bin/bash
# One block of segments of one sample through the CaloFlow performance analysis (build/caloflow_ana).
#   $1 = output version tag of the CaloFlow campaign (trees in .../caloflow/<tag>/)
#   $2 = sample: mb, jet10, jet20, jet30
#   $3 = first segment of the block
#   $4 = segments in the block
#   $5 = Psi2 mode of the trees to analyse (default truth; data: sepd)
# Missing trees (e.g. the 12 MB segments without a DST_GLOBAL) are counted, not errors.

INSTALLDIR="/sphenix/user/tmengel/flowSub/install"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

TAG="$1"
SAMPLE="$2"
FIRST="$3"
NSEG="$4"
MODE="${5:-truth}"
if [ -z "$TAG" ] || [ -z "$SAMPLE" ] || [ -z "$FIRST" ] || [ -z "$NSEG" ]; then
    echo "Error: usage caloflow_ana.sh <tag> <sample> <first segment> <n segments>"
    exit 1
fi

TREEDIR="/sphenix/tg/tg01/jets/tmengel/ppg14/caloflow/${TAG}"
OUTDIR="${TREEDIR}/ana/${SAMPLE}"
mkdir -p "$OUTDIR"
OUTFILE="${OUTDIR}/HISTS_CALOFLOW_ANA_${SAMPLE}-$(printf "%05d" "$FIRST").root"

/sphenix/user/tmengel/flowSub/build/caloflow_ana "$TREEDIR" "$SAMPLE" "$FIRST" "$NSEG" "$OUTFILE" "$MODE"
EXITCODE=$?
if [ $EXITCODE -ne 0 ]; then
    echo "Error: ${EXITCODE} running caloflow_ana on ${SAMPLE} segments ${FIRST}+${NSEG}"
    exit $EXITCODE
fi
echo "Job completed successfully"
exit 0
