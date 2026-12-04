#!/bin/bash
# One block of the native-vs-retowered EMCal flow comparison (macros/emcnat_ana.C):
#   emcnat_part.sh <sample> <first> <n>   -> output/emcnat/en_<sample>_<first>.root
SAMPLE="$1"; FIRST="$2"; N="$3"
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
OUTDIR=$D/output/${EMCNAT_DIR:-emcnat}; mkdir -p "$OUTDIR"
OUT=$OUTDIR/en_${SAMPLE}_$(printf %05d "$FIRST").root
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$WORK" || exit 1
cp "$D/macros/emcnat_ana.C" .
/usr/bin/time -f "elapsed %e s" root -l -b -q "emcnat_ana.C+(\"${SAMPLE}\", ${FIRST}, ${N}, \"${OUT}.tmp\")" 2>&1 | grep -v "does not exist"
[ -s "${OUT}.tmp" ] || { echo "Error: emcnat_ana failed"; exit 1; }
mv "${OUT}.tmp" "$OUT"
echo "Job completed successfully"
