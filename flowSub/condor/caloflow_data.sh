#!/bin/bash
# One Au+Au data segment through Fun4All_CaloFlow_Data.C (calorimeter v2 tree, no truth).
#   $1 = DST_CALOFITTING file (condor $(file)); the ZDC and sEPD partners are derived from its name
#   $2 = output version tag (same tag as the sim campaign, so the analysis sees both)
#   $3 = Psi2 used for the stored v2: sepd (default) or calo
#   $4 = number of events (default -1 = all)
# Output: /sphenix/tg/tg01/jets/tmengel/ppg14/caloflow/<tag>/data<run>/psi2<psi2>/TREE_CALOFLOW_data<run>_psi2<psi2>-<seg>.root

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
PSI2="${3:-sepd}"
NEVENTS="${4:--1}"
case "$PSI2" in
    sepd) PSI2MODE=1 ;;
    calo) PSI2MODE=2 ;;
    *)    echo "Error: unknown psi2 '$PSI2' (sepd, calo)"; exit 1 ;;
esac
SEPD_DST="${CALO_DST/CALOFITTING/SEPD_RAW}"
ZDC_DST="${CALO_DST/CALOFITTING/ZDC_RAW}"

# DST_CALOFITTING_..._v001-00054912-00003.root -> run 54912, segment 3
STEM="$(basename "$CALO_DST" .root)"
TAG="${STEM##*v001-}"
RUN=$((10#${TAG%%-*}))
SEG=$((10#${TAG##*-}))
SAMPLE="data${RUN}"

OUTDIR="/sphenix/tg/tg01/jets/tmengel/ppg14/caloflow/${VERSIONTAG}/${SAMPLE}/psi2${PSI2}"
mkdir -p "$OUTDIR"
OUTFILE="${OUTDIR}/TREE_CALOFLOW_${SAMPLE}_psi2${PSI2}-$(printf "%05d" "$SEG").root"

root -l -q -b "Fun4All_CaloFlow_Data.C(${NEVENTS}, \"${CALO_DST}\", \"${ZDC_DST}\", \"${SEPD_DST}\", \"${OUTFILE}\", ${PSI2MODE})"
EXITCODE=$?
if [ $EXITCODE -ne 0 ]; then
    echo "Error: ${EXITCODE} running Fun4All_CaloFlow_Data.C on ${CALO_DST}"
    exit $EXITCODE
fi
echo "Job completed successfully"
exit 0
