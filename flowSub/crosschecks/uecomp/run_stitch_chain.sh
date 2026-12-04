#!/bin/bash
# Distributed stitching of the Jet10/20/30 UECompTree samples, driven from the login node:
#   nohup ./run_stitch_chain.sh <tag> [nSegments=15000] [segPerJob=500] > logs/stitch_chain_<tag>.log 2>&1 &
# Stage 1: cross sections per sample and block (uecomp_xsec)       -> combine_xsec.py -> output/xsec_<tag>.txt
# Stage 2: stitched parts per sample and block (stitch_jets.C)     -> jets_stitched/parts/
# Stage 3: one job: merge (merge_parts.C) + plots (plot_truth_spectra.C)
# Each stage is submitted when every job of the previous one has left the queue and all its outputs exist.
TAG="${1:?usage: run_stitch_chain.sh <tag> [nSeg] [segPerJob]}"
NSEG="${2:-15000}"
PER="${3:-500}"
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
cd "$D" || exit 1
OUTDIR=/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/${TAG}/jets_stitched

wait_cluster() {
  while [ -n "$(condor_q "$1" -af ClusterId 2>/dev/null)" ]; do sleep 120; done
}
submit_stage() {  # stage argsfile -> cluster id
  mkdir -p "logs/stitch_$1"
  condor_submit stitch_part.job -a "stage = $1" -a "argsFile = $2" | awk '/submitted to cluster/ {gsub(/\./,"",$6); print $6}'
}

echo "$(date) chain start: tag ${TAG}, ${NSEG} segments, ${PER} per job"
# ---- stage 1
rm -rf "output/xsec_parts_${TAG}"
ARGS1=$D/logs/stitch_args_xsec_${TAG}.txt; : > "$ARGS1"
for s in 10 20 30; do for ((f = 0; f < NSEG; f += PER)); do n=$(( NSEG - f < PER ? NSEG - f : PER )); echo "xsec ${TAG} ${s} ${f} ${n}" >> "$ARGS1"; done; done
C1=$(submit_stage xsec "$ARGS1"); echo "$(date) stage 1 (cross sections): cluster ${C1}, $(wc -l < "$ARGS1") jobs"
wait_cluster "$C1"
N1=$(ls output/xsec_parts_${TAG}/xsec_jet*.txt 2>/dev/null | wc -l)
[ "$N1" -eq "$(wc -l < "$ARGS1")" ] || { echo "$(date) Error: only ${N1} cross-section parts"; exit 1; }
python3 macros/combine_xsec.py "output/xsec_${TAG}.txt" output/xsec_parts_${TAG}/xsec_jet*.txt || exit 1

# ---- stage 2
rm -rf "${OUTDIR}/parts"
ARGS2=$D/logs/stitch_args_stitch_${TAG}.txt; sed 's/^xsec /stitch /' "$ARGS1" > "$ARGS2"
C2=$(submit_stage stitch "$ARGS2"); echo "$(date) stage 2 (stitching): cluster ${C2}, $(wc -l < "$ARGS2") jobs"
wait_cluster "$C2"
N2=$(ls ${OUTDIR}/parts/part_*.root 2>/dev/null | wc -l)
[ "$N2" -eq "$(wc -l < "$ARGS2")" ] || { echo "$(date) Error: only ${N2} stitched parts"; exit 1; }

# ---- stage 3
ARGS3=$D/logs/stitch_args_merge_${TAG}.txt; echo "merge ${TAG}" > "$ARGS3"
C3=$(submit_stage merge "$ARGS3"); echo "$(date) stage 3 (merge + plots): cluster ${C3}"
wait_cluster "$C3"
grep -q "Job completed successfully" logs/stitch_merge/job-0.out && echo "$(date) chain done: ${OUTDIR}/TREE_UECOMP_jets_stitched.root, pdfs/truth_spectra.pdf" \
  || { echo "$(date) Error: merge job failed, see logs/stitch_merge/"; exit 1; }
