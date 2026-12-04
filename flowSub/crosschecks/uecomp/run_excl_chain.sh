#!/bin/bash
# Seed-exclusion study: 160 analysis jobs (segments 0-999 per sample, 25 per job) -> merge -> pdfs/seed_exclusion.pdf
#   nohup ./run_excl_chain.sh > logs/excl_chain.log 2>&1 &
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
cd "$D" || exit 1
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
wait_cluster() { while [ -n "$(condor_q $@ -af ClusterId 2>/dev/null)" ]; do sleep 60; done; }
A=logs/excl_args.txt; : > $A
for s in mb jet10 jet20 jet30; do for ((f = 0; f < 1000; f += 25)); do echo "$s $f 25" >> $A; done; done
mkdir -p logs/excl; rm -rf output/excl
C=$(condor_submit excl_part.job -a "argsFile = $D/$A" | awk '/submitted to cluster/ {gsub(/\./,"",$6); print $6}')
echo "$(date) analysis: cluster ${C}, $(wc -l < $A) jobs"
wait_cluster "$C"
O=$D/output/excl
echo "$(date) analysis: $(ls $O/ex_*_?????.root 2>/dev/null | wc -l)/160 blocks"
hadd -f -k "$O/ex_mb.root" "$O"/ex_mb_*.root > "$O/hadd_mb.log" 2>&1
hadd -f -k "$O/ex_jets.root" "$O"/ex_jet10_*.root "$O"/ex_jet20_*.root "$O"/ex_jet30_*.root > "$O/hadd_jets.log" 2>&1
W=$(mktemp -d); cp macros/excl_plot.C "$W/"
(cd "$W" && root -l -b -q "excl_plot.C+(\"$O/ex_mb.root\", \"$O/ex_jets.root\", \"$D/pdfs/seed_exclusion.pdf\")")
echo "$(date) done: pdfs/seed_exclusion.pdf"
