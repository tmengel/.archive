#!/bin/bash
# One block of the seed-exclusion study (macros/excl_ana.C):
#   excl_part.sh <sample> <first> <n>   -> output/excl/ex_<sample>_<first>.root
SAMPLE="$1"; FIRST="$2"; N="$3"
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
T=/sphenix/tg/tg01/jets/tmengel/ppg14
OUTDIR=$D/output/excl; mkdir -p "$OUTDIR"
OUT=$OUTDIR/ex_${SAMPLE}_$(printf %05d "$FIRST").root
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$WORK" || exit 1
cp "$D/macros/excl_ana.C" .
root -l -b -q "excl_ana.C+(\"$T/uecomp/v001_10092026\", \"$T/towerdump/v001_10092026\", \"${SAMPLE}\", ${FIRST}, ${N}, \"$D/output/xsec_v001_10092026_jet10x0.765.txt\", \"${OUT}.tmp\")" 2>&1 | grep -v "does not exist"
[ -s "${OUT}.tmp" ] || { echo "Error: excl_ana failed"; exit 1; }
mv "${OUT}.tmp" "$OUT"
echo "Job completed successfully"
