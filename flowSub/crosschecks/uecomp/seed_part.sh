#!/bin/bash
# One block of the seed analysis (macros/seed_ana.C):  seed_part.sh <pass> <sample> <first> <n>
PASS="$1"; SAMPLE="$2"; FIRST="$3"; N="$4"
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
OUTDIR=$D/output/seed_${PASS}; mkdir -p "$OUTDIR"
OUT=$OUTDIR/seed_${SAMPLE}_$(printf %05d "$FIRST").root
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$WORK" || exit 1
cp "$D/macros/seed_ana.C" .
root -l -b -q "seed_ana.C+(\"/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/v001_10092026\", \"${SAMPLE}\", ${FIRST}, ${N}, \"$D/output/xsec_v001_10092026_jet10x0.765.txt\", \"${OUT}.tmp\")"
[ -s "${OUT}.tmp" ] || { echo "Error: seed_ana failed"; exit 1; }
mv "${OUT}.tmp" "$OUT"
echo "Job completed successfully"
