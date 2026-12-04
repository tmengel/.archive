#!/bin/bash
# Rho omitted-jet scan, driven from the login node:
#   nohup ./run_rho_omit_chain.sh "<RhoOmitTree clusters>" > logs/rho_omit_chain.log 2>&1 &
# wait for the RhoOmitTree production -> 240 analysis jobs (segments 0-2999, 50 per job) -> merge -> pdfs/rho_omit.pdf
SIMS="$1"
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
cd "$D" || exit 1
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
wait_cluster() { while [ -n "$(condor_q $@ -af ClusterId 2>/dev/null)" ]; do sleep 120; done; }
wait_cluster $SIMS
for s in mb jet10 jet20 jet30; do echo "$(date) rhoomit ${s}: $(ls /sphenix/tg/tg01/jets/tmengel/ppg14/rhoomit/v001_10092026/$s 2>/dev/null | wc -l) files"; done
A=logs/rho_omit_args.txt; : > $A
for s in mb jet10 jet20 jet30; do for ((f = 0; f < 3000; f += 50)); do echo "$s $f 50" >> $A; done; done
mkdir -p logs/rhoomit; rm -rf output/rhoomit
C=$(condor_submit rho_omit_part.job -a "argsFile = $D/$A" | awk '/submitted to cluster/ {gsub(/\./,"",$6); print $6}')
echo "$(date) analysis: cluster ${C}, $(wc -l < $A) jobs"
wait_cluster "$C"
O=$D/output/rhoomit
echo "$(date) analysis: $(ls $O/ro_*_?????.root 2>/dev/null | wc -l)/240 blocks"
hadd -f -k "$O/ro_mb.root" "$O"/ro_mb_*.root > "$O/hadd_mb.log" 2>&1
hadd -f -k "$O/ro_jets.root" "$O"/ro_jet10_*.root "$O"/ro_jet20_*.root "$O"/ro_jet30_*.root > "$O/hadd_jets.log" 2>&1
W=$(mktemp -d); cp macros/rho_omit_plot.C "$W/"
(cd "$W" && root -l -b -q "rho_omit_plot.C+(\"$O/ro_mb.root\", \"$O/ro_jets.root\", \"$D/pdfs/rho_omit.pdf\")")
echo "$(date) done: pdfs/rho_omit.pdf"
