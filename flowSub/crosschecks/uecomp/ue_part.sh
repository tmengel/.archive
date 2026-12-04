#!/bin/bash
# One block of the pedestal analysis (macros/ue_ana.C):
#   ue_part.sh <pass> <sample> <first> <n>   -> output/ue_<pass>/ue_<sample>_<first>.root
# <pass> names the output directory (e.g. part1, full); the macro does parts 2-3 wherever UEConeTree friends exist.
PASS="$1"; SAMPLE="$2"; FIRST="$3"; N="$4"
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
T=/sphenix/tg/tg01/jets/tmengel/ppg14
OUTDIR=$D/output/ue_${PASS}; mkdir -p "$OUTDIR"
OUT=$OUTDIR/ue_${SAMPLE}_$(printf %05d "$FIRST").root
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$WORK" || exit 1
cp "$D/macros/ue_ana.C" .
root -l -b -q "ue_ana.C+(\"$T/uecomp/v001_10092026\", \"$T/uecone/v001_10092026\", \"${SAMPLE}\", ${FIRST}, ${N}, \"$D/output/xsec_v001_10092026_jet10x0.765.txt\", \"${OUT}.tmp\")" 2>&1 | grep -v "does not exist"
[ -s "${OUT}.tmp" ] || { echo "Error: ue_ana failed"; exit 1; }
mv "${OUT}.tmp" "$OUT"
echo "Job completed successfully"
