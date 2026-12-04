#!/bin/bash
# Pedestal checks, driven from the login node:
#   nohup ./run_ue_chain.sh <part1 cluster> "<cone clusters>" > logs/ue_chain.log 2>&1 &
# A: wait for the part-1 cluster (UECompTree only) -> merge -> pdfs/ue_part1.pdf
# B: wait for the UEConeTree clusters -> submit the full pass (1200 jobs) -> merge -> pdfs/ue_pedestal.pdf
P1="$1"; CONES="$2"
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
cd "$D" || exit 1
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
wait_cluster() { while [ -n "$(condor_q $@ -af ClusterId 2>/dev/null)" ]; do sleep 120; done; }
merge_plot() {  # pass pdfname
  local P=$1 O=$D/output/ue_$1
  hadd -f -k "$O/ue_mb.root" "$O"/ue_mb_*.root > "$O/hadd_mb.log" 2>&1
  hadd -f -k "$O/ue_jets.root" "$O"/ue_jet10_*.root "$O"/ue_jet20_*.root "$O"/ue_jet30_*.root > "$O/hadd_jets.log" 2>&1
  local W; W=$(mktemp -d); cp macros/ue_plot.C "$W/"
  (cd "$W" && root -l -b -q "ue_plot.C+(\"$O/ue_mb.root\", \"$O/ue_jets.root\", \"$D/pdfs/$2\")")
}

if [ -n "$P1" ]; then
  wait_cluster "$P1"
  echo "$(date) part 1: $(ls output/ue_part1/ue_*_?????.root 2>/dev/null | wc -l)/1200 blocks"
  merge_plot part1 ue_part1.pdf && echo "$(date) part 1 plotted: pdfs/ue_part1.pdf"
fi

wait_cluster $CONES
for s in mb jet10 jet20 jet30; do echo "$(date) cones ${s}: $(ls /sphenix/tg/tg01/jets/tmengel/ppg14/uecone/v001_10092026/$s 2>/dev/null | wc -l) files"; done
A=logs/ue_args_full.txt; : > $A
for s in mb jet10 jet20 jet30; do for ((f = 0; f < 15000; f += 50)); do echo "full $s $f 50" >> $A; done; done
mkdir -p logs/ue_full; rm -rf output/ue_full
C=$(condor_submit ue_part.job -a "pass = full" -a "argsFile = $D/$A" | awk '/submitted to cluster/ {gsub(/\./,"",$6); print $6}')
echo "$(date) full pass: cluster ${C}, $(wc -l < $A) jobs"
wait_cluster "$C"
echo "$(date) full pass: $(ls output/ue_full/ue_*_?????.root 2>/dev/null | wc -l)/1200 blocks"
merge_plot full ue_pedestal.pdf && echo "$(date) done: pdfs/ue_pedestal.pdf"
