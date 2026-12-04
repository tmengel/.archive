#!/bin/bash
# Remake pdfs/truth_spectra.pdf from the stitched file, with page 4 made in parallel:
#   nohup ./run_plot_chain.sh <tag> > logs/plot_chain_<tag>.log 2>&1 &
# 1. 90 jobs (stitch_part.sh rawhist, same sample x 500-segment blocks as the stitching) -> output/rawhist_<tag>/
# 2. one job (stitch_part.sh plot) -> pdfs/truth_spectra.{pdf,txt}
TAG="${1:?usage: run_plot_chain.sh <tag>}"
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
cd "$D" || exit 1
wait_cluster() { while [ -n "$(condor_q "$1" -af ClusterId 2>/dev/null)" ]; do sleep 60; done; }
submit_stage() { mkdir -p "logs/stitch_$1"; condor_submit stitch_part.job -a "stage = $1" -a "argsFile = $2" | awk '/submitted to cluster/ {gsub(/\./,"",$6); print $6}'; }

rm -rf "output/rawhist_${TAG}"
ARGS=$D/logs/stitch_args_rawhist_${TAG}.txt
sed 's/^xsec /rawhist /' "logs/stitch_args_xsec_${TAG}.txt" > "$ARGS"
C1=$(submit_stage rawhist "$ARGS"); echo "$(date) rawhist: cluster ${C1}, $(wc -l < "$ARGS") jobs"
wait_cluster "$C1"
N=$(ls output/rawhist_${TAG}/raw_jet*.root 2>/dev/null | wc -l)
[ "$N" -eq "$(wc -l < "$ARGS")" ] || { echo "$(date) Error: only ${N} histogram files"; exit 1; }
echo "plot ${TAG}" > "logs/stitch_args_plot_${TAG}.txt"
C2=$(submit_stage plot "logs/stitch_args_plot_${TAG}.txt"); echo "$(date) plot: cluster ${C2}"
wait_cluster "$C2"
grep -q "Job completed successfully" logs/stitch_plot/job-0.out && echo "$(date) done: pdfs/truth_spectra.pdf" || { echo "$(date) Error: plot job failed"; exit 1; }
