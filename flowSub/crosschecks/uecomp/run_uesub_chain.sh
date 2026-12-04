#!/bin/bash
# Flow-modulated UE subtraction scan: 160 analysis jobs (segments 0-999 per sample, 25 per job) -> merge -> pdfs/uesub_scan.pdf
#   nohup ./run_uesub_chain.sh > logs/uesub_chain.log 2>&1 &
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
cd "$D" || exit 1
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
wait_cluster() { while [ -n "$(condor_q $@ -af ClusterId 2>/dev/null)" ]; do sleep 60; done; }
A=logs/uesub_args.txt; : > $A
for s in mb jet10 jet20 jet30; do for ((f = 0; f < 1000; f += 25)); do echo "$s $f 25" >> $A; done; done
mkdir -p logs/uesub; rm -rf output/uesub
C=$(condor_submit uesub_part.job -a "argsFile = $D/$A" | awk '/submitted to cluster/ {gsub(/\./,"",$6); print $6}')
echo "$(date) analysis: cluster ${C}, $(wc -l < $A) jobs"
wait_cluster "$C"
O=$D/output/uesub
echo "$(date) analysis: $(ls $O/us_*_?????.root 2>/dev/null | wc -l)/160 blocks"
hadd -f -k "$O/us_mb.root" "$O"/us_mb_*.root > "$O/hadd_mb.log" 2>&1
hadd -f -k "$O/us_jets.root" "$O"/us_jet10_*.root "$O"/us_jet20_*.root "$O"/us_jet30_*.root > "$O/hadd_jets.log" 2>&1
W=$(mktemp -d); cp macros/uesub_plot.C macros/uemod_plot.C "$W/"
(cd "$W" && root -l -b -q "uesub_plot.C+(\"$O/us_mb.root\", \"$O/us_jets.root\", \"$D/pdfs/uesub_scan.pdf\")")
(cd "$W" && root -l -b -q "uemod_plot.C+(\"$O/us_mb.root\", \"$O/us_jets.root\", \"$D/pdfs/uesub_modulation.pdf\")")
echo "$(date) done: pdfs/uesub_scan.pdf, pdfs/uesub_modulation.pdf"
