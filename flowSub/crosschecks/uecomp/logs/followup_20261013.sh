#!/bin/bash
# one-off (2026-10-13): finish the 10/20/32 restitch (merge running in cluster 336868, then plot), then
# restitch 10/20/32 with Jet10 sigma_eff x 0.765 (output/xsec_v001_10092026_jet10x0.765.txt)
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
cd "$D" || exit 1
L=logs/restitch_v001_10092026.log
while [ -n "$(condor_q 336868 -af ClusterId 2>/dev/null)" ]; do sleep 60; done
grep -q "Job completed successfully" logs/stitch_merge/job-0.out || { echo "$(date) Error: merge 336868 failed" >> $L; exit 1; }
echo "$(date) merge 336868 done (edges 10:20:32)" >> $L
mkdir -p logs/stitch_plot
echo "plot v001_10092026" > logs/stitch_args_plot_v001_10092026.txt
C=$(condor_submit stitch_part.job -a "stage = plot" -a "argsFile = $D/logs/stitch_args_plot_v001_10092026.txt" | awk '/submitted to cluster/ {gsub(/\./,"",$6); print $6}')
echo "$(date) plot (edges 10:20:32): cluster ${C}" >> $L
while [ -n "$(condor_q "$C" -af ClusterId 2>/dev/null)" ]; do sleep 60; done
grep -q "Job completed successfully" logs/stitch_plot/job-0.out || { echo "$(date) Error: plot failed" >> $L; exit 1; }
echo "$(date) done: edges 10:20:32, pdfs/truth_spectra.pdf" >> $L
./run_restitch.sh v001_10092026 10:20:32 "$D/output/xsec_v001_10092026_jet10x0.765.txt" >> $L 2>&1
