#!/bin/bash
# Restitch with new window edges, reusing output/xsec_<tag>.txt and output/rawhist_<tag>/:
#   nohup ./run_restitch.sh <tag> <e10:e20:e30> [cross-section file] > logs/restitch_<tag>.log 2>&1 &
# stitch (90 jobs) -> merge (1 job) -> plot (1 job). The current merged file and PDF are first renamed with
# the edges they were made with (read from the stitch_args file of the last stitching).
TAG="${1:?usage: run_restitch.sh <tag> <e10:e20:e30>}"
EDGES="${2:?usage: run_restitch.sh <tag> <e10:e20:e30>}"
XSECFILE="${3:-}"   # empty: output/xsec_<tag>.txt
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
cd "$D" || exit 1
OUTDIR=/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/${TAG}/jets_stitched
wait_cluster() { while [ -n "$(condor_q "$1" -af ClusterId 2>/dev/null)" ]; do sleep 60; done; }
submit_stage() { mkdir -p "logs/stitch_$1"; condor_submit stitch_part.job -a "stage = $1" -a "argsFile = $2" -a "xsecFile = ${XSECFILE}" | awk '/submitted to cluster/ {gsub(/\./,"",$6); print $6}'; }

OLD=$(awk 'NR==1 {print ($6 == "" ? "10:20:30" : $6)}' "logs/stitch_args_stitch_${TAG}.txt" 2>/dev/null)
OLDTAG=edges${OLD//:/-}
[ -f "${OUTDIR}/TREE_UECOMP_jets_stitched.root" ] && mv "${OUTDIR}/TREE_UECOMP_jets_stitched.root" "${OUTDIR}/TREE_UECOMP_jets_stitched_${OLDTAG}.root"
for f in pdfs/truth_spectra.pdf pdfs/truth_spectra.txt; do [ -f "$f" ] && mv "$f" "${f%.*}_${OLDTAG}.${f##*.}"; done
echo "$(date) previous stitching (edges ${OLD}) kept as *_${OLDTAG}*; new edges ${EDGES}, cross sections ${XSECFILE:-output/xsec_${TAG}.txt}"

rm -rf "${OUTDIR}/parts"
ARGS=$D/logs/stitch_args_stitch_${TAG}.txt
sed "s/^xsec \(.*\)$/stitch \1 ${EDGES}/" "logs/stitch_args_xsec_${TAG}.txt" > "$ARGS"
C1=$(submit_stage stitch "$ARGS"); echo "$(date) stitch: cluster ${C1}, $(wc -l < "$ARGS") jobs"
wait_cluster "$C1"
N=$(ls ${OUTDIR}/parts/part_*.root 2>/dev/null | wc -l)
[ "$N" -eq "$(wc -l < "$ARGS")" ] || { echo "$(date) Error: only ${N} parts"; exit 1; }
echo "merge ${TAG}" > "logs/stitch_args_merge_${TAG}.txt"
C2=$(submit_stage merge "logs/stitch_args_merge_${TAG}.txt"); echo "$(date) merge: cluster ${C2}"
wait_cluster "$C2"
grep -q "Job completed successfully" logs/stitch_merge/job-0.out || { echo "$(date) Error: merge failed"; exit 1; }
echo "plot ${TAG}" > "logs/stitch_args_plot_${TAG}.txt"
C3=$(submit_stage plot "logs/stitch_args_plot_${TAG}.txt"); echo "$(date) plot: cluster ${C3}"
wait_cluster "$C3"
grep -q "Job completed successfully" logs/stitch_plot/job-0.out && echo "$(date) done: edges ${EDGES}, pdfs/truth_spectra.pdf" || { echo "$(date) Error: plot failed"; exit 1; }
