#!/bin/bash
# sEPD vs calo-plane flow study: 160 analysis jobs (segments 0-999 per sample, 25 per job) -> merge -> pdfs/flow_sepd.pdf
#   nohup ./run_sepd_chain.sh > logs/sepd_chain.log 2>&1 &
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
cd "$D" || exit 1
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
wait_cluster() { while [ -n "$(condor_q $@ -af ClusterId 2>/dev/null)" ]; do sleep 60; done; }
A=logs/sepd_args.txt; : > $A
for s in mb jet10 jet20 jet30; do for ((f = 0; f < 1000; f += 25)); do echo "$s $f 25" >> $A; done; done
mkdir -p logs/sepd; rm -rf output/sepd
C=$(condor_submit sepd_part.job -a "argsFile = $D/$A" | awk '/submitted to cluster/ {gsub(/\./,"",$6); print $6}')
echo "$(date) analysis: cluster ${C}, $(wc -l < $A) jobs"
wait_cluster "$C"
O=$D/output/sepd
echo "$(date) analysis: $(ls $O/se_*_?????.root 2>/dev/null | wc -l)/160 blocks"
hadd -f -k "$O/se_mb.root" "$O"/se_mb_*.root > "$O/hadd_mb.log" 2>&1
hadd -f -k "$O/se_jets.root" "$O"/se_jet10_*.root "$O"/se_jet20_*.root "$O"/se_jet30_*.root > "$O/hadd_jets.log" 2>&1
W=$(mktemp -d); cp macros/sepd_plot.C "$W/"
(cd "$W" && root -l -b -q "sepd_plot.C+(\"$O/se_mb.root\", \"$O/se_jets.root\", \"$D/pdfs/flow_sepd.pdf\")")
echo "$(date) done: pdfs/flow_sepd.pdf"
