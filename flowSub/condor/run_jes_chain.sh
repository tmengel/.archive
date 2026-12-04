#!/bin/bash
# Jet energy scale / resolution with the embedding production: truth jets matched to their PYTHIA-only reco partners
# (this chain, condor/pyreco_list.job) and to their embedded reco partners with the iterative (Sub1, no flow) and the
# rho subtraction (the jstg03 JetPerf trees, rho_calib/perf/v002/emb_<sample>, std payload).
#   ./run_jes_chain.sh submit     PYTHIA-only jet trees for the DSTs that have none (PERJOB DSTs per job, repeatable)
#   ./run_jes_chain.sh fill       condor jobs: match and fill histograms per sample (jes_fill.C)
#   ./run_jes_chain.sh plot       hadd per sample, stitched JES / JER pages (jes_plot.C)
#   ./run_jes_chain.sh rcfill     condor jobs: random-cone delta pT per sample (rc_fill.C, jstg03 cones)
#   ./run_jes_chain.sh rcplot     hadd per sample, random-cone pages (rc_plot.C) -> pdfs/rc_deltapt.pdf
#   ./run_jes_chain.sh seedsubmit seed trees of the iterative and the jstg03 rho method (seedtree_list.job, PERJOB DSTs)
#   ./run_jes_chain.sh seedfill   condor jobs: seed checks per sample (seedcmp_fill.C)
#   ./run_jes_chain.sh seedplot   hadd, stitched seed-check pages (seedcmp_plot.C) -> pdfs/seeds_rho_v2.pdf
#   ./run_jes_chain.sh rfsubmit   rho + EMCal flow trees (Fun4All_RhoFlow_Sim.C, rhoflow_list.job, PERJOB DSTs): all
#                                 jstg03 subtractions + rho with the n = 2 / n = 1-4 EMCal modulation -> hijing_emb/rhoflow
#   ./run_jes_chain.sh rffill     condor jobs: jes_fill.C and rc_fill.C with source rhoflow -> hijing_emb/rhoflow/fill
#   ./run_jes_chain.sh rfplot     hadd, rho + flow vs iterative + flow pages (rhoflow_plot.C) -> pdfs/rhoflow_cmp.pdf
SAMPLES="${SAMPLES:-Detroit Jet10 Jet15 Jet20 Jet30 Jet40 Jet50}"
PERJOB="${PERJOB:-100}"
cd /sphenix/user/tmengel/flowSub/condor || exit 1
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
# after setup.sh: sphenix_setup.sh overwrites BASE
BASE=/sphenix/tg/tg01/jets/tmengel/hijing_emb
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
if [ "$1" = "submit" ]; then
  for t in $SAMPLES; do
    mkdir -p logs/pyreco/$t
    A=logs/pyreco_args_$t.txt; rm -f $A $A.part*
    ls $BASE/$t/ | sed -n 's/^DST_EMBEDCALO_'$t'_sHijing_0_20fm-0000000031-0*\([0-9]*\)-\([01]\)\.root$/\1:\2/p' | while read -r it; do
      [ -s "$BASE/pyreco/$t/TREE_PYRECO_${t}-$(printf %06d ${it%%:*})-${it#*:}.root" ] && continue
      echo "$it"
    done | xargs -r -n $PERJOB | sed "s/^/$t /" > $A
    N=$(wc -l < $A); NI=$(wc -w < $A); NI=$((NI - N))
    [ $N -gt 0 ] && condor_submit pyreco_list.job -a "trigger=$t" -a "argsFile=$PWD/$A" | tail -1
    echo "$(date) $t: $NI DSTs in $N jobs"
  done
elif [ "$1" = "fill" ]; then
  # stitched: weight sigma_eff / N (N = analysed events = PYTHIA-only trees x 100), windows in the leading truth jet
  # pT as in run_emcflow_chain.sh stitch; blocks of BLOCK DSTs
  BLOCK="${BLOCK:-1000}"; X=$D/output/xsec_embed.txt
  mkdir -p $BASE/pyreco/fill logs/pyreco
  A=logs/pyreco/fill_args.txt; : > $A
  for t in $SAMPLES; do
    sig=$(awk -v t=$t '$1==t{print $5}' $X); ndst=$(ls $BASE/$t | grep -c '^DST_EMBEDCALO_'); nev=$(( $(ls $BASE/pyreco/$t | grep -c '^TREE_PYRECO_') * 100 ))
    case $t in Detroit) lo=-1; hi=10;; Jet10) lo=10; hi=15;; Jet15) lo=15; hi=20;; Jet20) lo=20; hi=30;; Jet30) lo=30; hi=40;; Jet40) lo=40; hi=50;; Jet50) lo=50; hi=1e9;; esac
    w=$(awk -v s=$sig -v n=$nev 'BEGIN{printf "%.8g", s/n}')
    echo "$t: sigma_eff $sig pb, $nev events, weight $w pb, window [$lo, $hi)"
    for ((i = 0; i < ndst; i += BLOCK)); do echo "$t $i $BLOCK $w $lo $hi $BASE/pyreco/fill/jes_${t}_$(printf %05d $i).root" >> $A; done
  done
  condor_submit jes_fill.job -a "argsFile=$PWD/$A" | tail -1
elif [ "$1" = "plot" ]; then
  hadd -f $BASE/pyreco/jes_stitched.root $BASE/pyreco/fill/jes_*.root > /dev/null || exit 1
  W=$(mktemp -d); cp $D/macros/jes_plot.C $W/
  (cd $W && root -l -b -q "jes_plot.C+(\"$BASE/pyreco/jes_stitched.root\", \"$D/pdfs/jes_stitched.pdf\")" 2>&1 | grep "wrote")
elif [ "$1" = "rcfill" ]; then
  # random-cone delta pT per sample (rc_fill.C), unweighted, blocks of BLOCK DSTs
  BLOCK="${BLOCK:-1000}"; mkdir -p $BASE/pyreco/rcfill logs/pyreco
  A=logs/pyreco/rcfill_args.txt; : > $A
  for t in $SAMPLES; do
    ndst=$(ls $BASE/$t | grep -c '^DST_EMBEDCALO_')
    for ((i = 0; i < ndst; i += BLOCK)); do echo "$t $i $BLOCK $BASE/pyreco/rcfill/rc_${t}_$(printf %05d $i).root" >> $A; done
  done
  condor_submit rc_fill.job -a "argsFile=$PWD/$A" | tail -1
elif [ "$1" = "rcplot" ]; then
  for t in $SAMPLES; do hadd -f $BASE/pyreco/rc_${t}.root $BASE/pyreco/rcfill/rc_${t}_*.root > /dev/null || exit 1; done
  W=$(mktemp -d); cp $D/macros/rc_plot.C $W/
  (cd $W && root -l -b -q "rc_plot.C+(\"$BASE/pyreco\", \"$D/pdfs/rc_deltapt.pdf\")" 2>&1 | grep "wrote")
elif [ "$1" = "seedsubmit" ]; then
  # seed trees (Fun4All_SeedTree_Sim.C, jstg03 environment) for the DSTs that have none, PERJOB DSTs per job
  for t in $SAMPLES; do
    mkdir -p logs/seeds/$t
    A=logs/seeds_args_$t.txt; rm -f $A
    ls $BASE/$t/ | sed -n 's/^DST_EMBEDCALO_'$t'_sHijing_0_20fm-0000000031-0*\([0-9]*\)-\([01]\)\.root$/\1:\2/p' | while read -r it; do
      [ -s "$BASE/seeds/$t/TREE_SEEDS_${t}-$(printf %06d ${it%%:*})-${it#*:}.root" ] && continue
      echo "$it"
    done | xargs -r -n $PERJOB | sed "s/^/$t /" > $A
    N=$(wc -l < $A); NI=$(wc -w < $A); NI=$((NI - N))
    [ $N -gt 0 ] && condor_submit seedtree_list.job -a "trigger=$t" -a "argsFile=$PWD/$A" | tail -1
    echo "$(date) $t: $NI DSTs in $N jobs"
  done
elif [ "$1" = "rfsubmit" ]; then
  for t in $SAMPLES; do
    mkdir -p logs/rhoflow/$t
    A=logs/rhoflow_args_$t.txt; rm -f $A
    ls $BASE/$t/ | sed -n 's/^DST_EMBEDCALO_'$t'_sHijing_0_20fm-0000000031-0*\([0-9]*\)-\([01]\)\.root$/\1:\2/p' | while read -r it; do
      f="$BASE/rhoflow/$t/RHOFLOW_${t}-$(printf %06d ${it%%:*})-${it#*:}"
      [ -s "$f.root" ] && [ -s "${f}_qn.root" ] && continue
      echo "$it"
    done | xargs -r -n $PERJOB | sed "s/^/$t /" > $A
    N=$(wc -l < $A); NI=$(wc -w < $A); NI=$((NI - N))
    [ $N -gt 0 ] && condor_submit rhoflow_list.job -a "trigger=$t" -a "argsFile=$PWD/$A" | tail -1
    echo "$(date) $t: $NI DSTs in $N jobs"
  done
elif [ "$1" = "rffill" ]; then
  # as fill (weights sigma_eff / N with N = rhoflow trees x 100, windows) and rcfill, on the rhoflow trees
  BLOCK="${BLOCK:-1000}"; X=$D/output/xsec_embed.txt
  mkdir -p $BASE/rhoflow/fill logs/pyreco
  A=logs/pyreco/rffill_jes_args.txt; B=logs/pyreco/rffill_rc_args.txt; : > $A; : > $B
  for t in $SAMPLES; do
    sig=$(awk -v t=$t '$1==t{print $5}' $X); ndst=$(ls $BASE/$t | grep -c '^DST_EMBEDCALO_'); nev=$(( $(ls $BASE/rhoflow/$t | grep -c '^RHOFLOW_.*[01]\.root$') * 100 ))
    case $t in Detroit) lo=-1; hi=10;; Jet10) lo=10; hi=15;; Jet15) lo=15; hi=20;; Jet20) lo=20; hi=30;; Jet30) lo=30; hi=40;; Jet40) lo=40; hi=50;; Jet50) lo=50; hi=1e9;; esac
    w=$(awk -v s=$sig -v n=$nev 'BEGIN{printf "%.8g", s/n}')
    echo "$t: sigma_eff $sig pb, $nev events, weight $w pb, window [$lo, $hi)"
    for ((i = 0; i < ndst; i += BLOCK)); do
      echo "$t $i $BLOCK $w $lo $hi $BASE/rhoflow/fill/jes_${t}_$(printf %05d $i).root rhoflow" >> $A
      echo "$t $i $BLOCK $BASE/rhoflow/fill/rc_${t}_$(printf %05d $i).root rhoflow" >> $B
    done
  done
  condor_submit jes_fill.job -a "argsFile=$PWD/$A" | tail -1
  condor_submit rc_fill.job -a "argsFile=$PWD/$B" | tail -1
elif [ "$1" = "rfplot" ]; then
  for t in $SAMPLES; do
    hadd -f $BASE/rhoflow/jes_rf_${t}.root $BASE/rhoflow/fill/jes_${t}_*.root > /dev/null || exit 1
    hadd -f $BASE/rhoflow/rc_rf_${t}.root $BASE/rhoflow/fill/rc_${t}_*.root > /dev/null || exit 1
  done
  hadd -f $BASE/rhoflow/jes_rf_stitched.root $BASE/rhoflow/jes_rf_{Detroit,Jet10,Jet15,Jet20,Jet30,Jet40,Jet50}.root > /dev/null || exit 1
  W=$(mktemp -d); cp $D/macros/rhoflow_plot.C $W/
  (cd $W && root -l -b -q "rhoflow_plot.C+(\"$BASE/rhoflow\", \"$D/pdfs/rhoflow_cmp.pdf\")" 2>&1 | grep "wrote")
elif [ "$1" = "seedfill" ]; then
  # seed checks per sample (seedcmp_fill.C): stitched weights sigma_eff / N (N = seed trees x 100 events, all events
  # before the min.-bias filter of the trees) and windows as in fill
  BLOCK="${BLOCK:-1000}"; X=$D/output/xsec_embed.txt
  mkdir -p $BASE/seeds/fill logs/seeds
  A=logs/seeds/fill_args.txt; : > $A
  for t in $SAMPLES; do
    sig=$(awk -v t=$t '$1==t{print $5}' $X); ntree=$(ls $BASE/seeds/$t | grep -c '^TREE_SEEDS_'); nev=$((ntree * 100))
    case $t in Detroit) lo=-1; hi=10;; Jet10) lo=10; hi=15;; Jet15) lo=15; hi=20;; Jet20) lo=20; hi=30;; Jet30) lo=30; hi=40;; Jet40) lo=40; hi=50;; Jet50) lo=50; hi=1e9;; esac
    w=$(awk -v s=$sig -v n=$nev 'BEGIN{printf "%.8g", s/n}')
    echo "$t: sigma_eff $sig pb, $nev events, weight $w pb, window [$lo, $hi)"
    for ((i = 0; i < ntree; i += BLOCK)); do echo "$t $i $BLOCK $w $lo $hi $BASE/seeds/fill/seeds_${t}_$(printf %05d $i).root" >> $A; done
  done
  condor_submit seedcmp_fill.job -a "argsFile=$PWD/$A" | tail -1
elif [ "$1" = "seedplot" ]; then
  for t in $SAMPLES; do hadd -f $BASE/seeds/seeds_${t}.root $BASE/seeds/fill/seeds_${t}_*.root > /dev/null || exit 1; done
  hadd -f $BASE/seeds/seeds_stitched.root $BASE/seeds/seeds_{Detroit,Jet10,Jet15,Jet20,Jet30,Jet40,Jet50}.root > /dev/null || exit 1
  W=$(mktemp -d); cp $D/macros/seedcmp_plot.C $W/
  (cd $W && root -l -b -q "seedcmp_plot.C+(\"$BASE/seeds\", \"$D/pdfs/seeds_rho_v2.pdf\")" 2>&1 | grep "wrote")
else
  echo "usage: run_jes_chain.sh submit|fill|plot|rcfill|rcplot|seedsubmit|seedfill|seedplot|rfsubmit|rffill|rfplot"
fi
