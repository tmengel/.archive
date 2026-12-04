#!/bin/bash
# Tower-benchmark flow study: 160 analysis jobs (segments 0-999 per sample, 25 per job) -> merge -> pdfs/flow_tower.pdf
#   nohup ./run_flowtow_chain.sh > logs/flowtow_chain.log 2>&1 &
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
cd "$D" || exit 1
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
wait_cluster() { while [ -n "$(condor_q $@ -af ClusterId 2>/dev/null)" ]; do sleep 60; done; }
A=logs/flowtow_args.txt; : > $A
for s in mb jet10 jet20 jet30; do for ((f = 0; f < 1000; f += 25)); do echo "$s $f 25" >> $A; done; done
mkdir -p logs/flowtow; rm -rf output/flowtow
C=$(condor_submit flowtow_part.job -a "argsFile = $D/$A" | awk '/submitted to cluster/ {gsub(/\./,"",$6); print $6}')
echo "$(date) analysis: cluster ${C}, $(wc -l < $A) jobs"
wait_cluster "$C"
O=$D/output/flowtow
echo "$(date) analysis: $(ls $O/ft_*_?????.root 2>/dev/null | wc -l)/160 blocks"
hadd -f -k "$O/ft_mb.root" "$O"/ft_mb_*.root > "$O/hadd_mb.log" 2>&1
hadd -f -k "$O/ft_jets.root" "$O"/ft_jet10_*.root "$O"/ft_jet20_*.root "$O"/ft_jet30_*.root > "$O/hadd_jets.log" 2>&1
W=$(mktemp -d); cp macros/flowtow_plot.C "$W/"
(cd "$W" && root -l -b -q "flowtow_plot.C+(\"$O/ft_mb.root\", \"$O/ft_jets.root\", \"$D/pdfs/flow_tower.pdf\")")
echo "$(date) done: pdfs/flow_tower.pdf"
