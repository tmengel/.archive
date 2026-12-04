#!/bin/bash
# One block of the sEPD vs calo plane study (macros/sepd_ana.C):
#   sepd_part.sh <sample> <first> <n>   -> output/sepd/se_<sample>_<first>.root
SAMPLE="$1"; FIRST="$2"; N="$3"
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
T=/sphenix/tg/tg01/jets/tmengel/ppg14
OUTDIR=$D/output/sepd; mkdir -p "$OUTDIR"
OUT=$OUTDIR/se_${SAMPLE}_$(printf %05d "$FIRST").root
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$WORK" || exit 1
cp "$D/macros/sepd_ana.C" .
root -l -b -q "sepd_ana.C+(\"$T/uecomp/v001_10092026\", \"$T/towerdump/v001_10092026\", \"${SAMPLE}\", ${FIRST}, ${N}, \"$D/output/xsec_v001_10092026_jet10x0.765.txt\", \"${OUT}.tmp\")" 2>&1 | grep -v "does not exist"
[ -s "${OUT}.tmp" ] || { echo "Error: sepd_ana failed"; exit 1; }
mv "${OUT}.tmp" "$OUT"
echo "Job completed successfully"
