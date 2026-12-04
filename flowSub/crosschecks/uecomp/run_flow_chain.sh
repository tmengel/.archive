#!/bin/bash
# Flow-estimation study: 600 analysis jobs (segments 0-14999 per sample, 100 per job) -> merge -> pdfs/flow_estimation.pdf, pdfs/flow_distributions.pdf
#   nohup ./run_flow_chain.sh > logs/flow_chain.log 2>&1 &
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
cd "$D" || exit 1
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
wait_cluster() { while [ -n "$(condor_q $@ -af ClusterId 2>/dev/null)" ]; do sleep 60; done; }
A=logs/flow_args.txt; : > $A
for s in mb jet10 jet20 jet30; do for ((f = 0; f < 15000; f += 100)); do echo "$s $f 100" >> $A; done; done
mkdir -p logs/flow; rm -rf output/flow
C=$(condor_submit flow_part.job -a "argsFile = $D/$A" | awk '/submitted to cluster/ {gsub(/\./,"",$6); print $6}')
echo "$(date) analysis: cluster ${C}, $(wc -l < $A) jobs"
wait_cluster "$C"
O=$D/output/flow
echo "$(date) analysis: $(ls $O/fl_*_?????.root 2>/dev/null | wc -l)/600 blocks"
hadd -f -k "$O/fl_mb.root" "$O"/fl_mb_*.root > "$O/hadd_mb.log" 2>&1
hadd -f -k "$O/fl_jets.root" "$O"/fl_jet10_*.root "$O"/fl_jet20_*.root "$O"/fl_jet30_*.root > "$O/hadd_jets.log" 2>&1
W=$(mktemp -d); cp macros/flow_plot.C macros/flow_dist_plot.C "$W/"
(cd "$W" && root -l -b -q "flow_plot.C+(\"$O/fl_mb.root\", \"$O/fl_jets.root\", \"$D/pdfs/flow_estimation.pdf\")")
(cd "$W" && root -l -b -q "flow_dist_plot.C+(\"$O/fl_mb.root\", \"$O/fl_jets.root\", \"$D/pdfs/flow_distributions.pdf\")")
echo "$(date) done: pdfs/flow_estimation.pdf, pdfs/flow_distributions.pdf"
