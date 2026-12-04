#!/bin/bash
# Analysis trees + QA of the embedding production: for each trigger, submit EmcFlowTree / EmbedQA jobs
# (condor/emcflow_list.job, PERJOB DSTs per job) for the DSTs that exist and have no tree yet, then merge: emcflow_ana
# over the trees, hadd of the QA histograms, emcflow_plot and embed_qa_plot.
#   ./run_emcflow_chain.sh submit      submit jobs for the available DSTs (repeatable; existing trees are skipped)
#   ./run_emcflow_chain.sh merge       summaries, QA hadd and plots per trigger
#   ./run_emcflow_chain.sh stitch <t>  weighted summary of one trigger in its leading-pT window (output/xsec_embed.txt)
#   ./run_emcflow_chain.sh stitchmerge hadd of the 7 stitched summaries -> merged/ana_stitched.root and the plots,
#                                      plus the stitching / embedding QA summary pdfs/embed_summary.pdf
PERJOB="${PERJOB:-20}"
TRIGGERS="${TRIGGERS:-Jet10 Jet15 Jet20 Jet30 Jet40 Jet50 Detroit}"
cd /sphenix/user/tmengel/flowSub/condor || exit 1
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
# after setup.sh: sphenix_setup.sh overwrites BASE
BASE=/sphenix/tg/tg01/jets/tmengel/hijing_emb
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
if [ "$1" = "submit" ]; then
  for t in $TRIGGERS; do
    mkdir -p logs/emcflow/$t
    A=logs/emcflow_args_$t.txt; rm -f $A $A.part*
    # items "<segment>:<half>" of the DSTs without tree, PERJOB per line
    ls $BASE/$t/ | sed -n 's/^DST_EMBEDCALO_'$t'_sHijing_0_20fm-0000000031-0*\([0-9]*\)-\([01]\)\.root$/\1:\2/p' | while read -r it; do
      [ -s "$BASE/emcflow/$t/TREE_EMCFLOW_${t}-$(printf %06d ${it%%:*})-${it#*:}.root" ] && continue
      echo "$it"
    done | xargs -r -n $PERJOB | sed "s/^/$t /" > $A
    N=$(wc -l < $A); NI=$(wc -w < $A); NI=$((NI - N))
    if [ $N -gt 0 ]; then
      split -l 15000 -d $A $A.part
      for p in $A.part*; do
        condor_submit emcflow_list.job -a "trigger=$t" -a "argsFile=$PWD/$p" | tail -1
      done
    fi
    echo "$(date) $t: $NI DSTs in $N jobs"
  done
elif [ "$1" = "merge" ]; then
  mkdir -p $BASE/emcflow/merged $D/pdfs
  for t in $TRIGGERS; do
    n=$(ls $BASE/emcflow/$t/TREE_EMCFLOW_${t}-*.root 2>/dev/null | wc -l); [ $n -eq 0 ] && continue
    # compile in a private directory: concurrent merge jobs raced on the ACLiC build in macros/ (2026-10-24)
    W=$(mktemp -d); cp $D/macros/emcflow_ana.C $D/macros/emcflow_plot.C $D/macros/embed_qa_plot.C $W/
    (cd $W && root -l -b -q "emcflow_ana.C+(\"$BASE/emcflow/$t/TREE_EMCFLOW_${t}-*.root\", \"$BASE/emcflow/merged/ana_${t}.root\")" 2>&1 | grep "emcflow_ana:\|rror")
    (cd $W && root -l -b -q "emcflow_plot.C+(\"$BASE/emcflow/merged/ana_${t}.root\", \"$D/pdfs/emcflow_${t}.pdf\", \"PYTHIA8 ${t} + HIJING\")" 2>&1 | grep "wrote")
    ls $BASE/emcflow/qa/$t/QA_EMBED_${t}-*.root > $W/qa.list
    hadd -f -k $BASE/emcflow/merged/qa_${t}.root @$W/qa.list > $W/hadd.log 2>&1 || { echo "hadd of the $t QA failed, see $W/hadd.log"; continue; }
    (cd $W && root -l -b -q "embed_qa_plot.C+(\"$BASE/emcflow/merged/qa_${t}.root\", \"$D/pdfs/embed_qa_${t}.pdf\", \"PYTHIA8 ${t} + HIJING\")" 2>&1 | grep "wrote")
  done
elif [ "$1" = "stitch" ]; then
  # weight = sigma_eff / N_events (all events of the trigger: DSTs x 100); windows by the leading truth jet pT
  # (R = 0.4, |eta| < 1.1; 0 = no jet > 10 GeV): Detroit < 10, Jet10 10-15, Jet15 15-20, Jet20 20-30, Jet30 30-40,
  # Jet40 40-50, Jet50 >= 50
  t=$2; X=$D/output/xsec_embed.txt
  [ -s "$X" ] || { echo "no $X"; exit 1; }
  # N = events actually analysed (trees x 100), not DSTs: on 2026-10-24 Jet15 had 1,996 DSTs without trees
  sig=$(awk -v t=$t '$1==t{print $5}' $X); nev=$(( $(ls $BASE/emcflow/$t | grep -c '^TREE_EMCFLOW_') * 100 ))
  case $t in Detroit) lo=-1; hi=10;; Jet10) lo=10; hi=15;; Jet15) lo=15; hi=20;; Jet20) lo=20; hi=30;; Jet30) lo=30; hi=40;; Jet40) lo=40; hi=50;; Jet50) lo=50; hi=1e9;; *) echo "unknown trigger $t"; exit 1;; esac
  w=$(awk -v s=$sig -v n=$nev 'BEGIN{printf "%.8g", s/n}')
  echo "$t: sigma_eff $sig pb, $nev events, weight $w pb, window [$lo, $hi)"
  mkdir -p $BASE/emcflow/merged
  W=$(mktemp -d); cp $D/macros/emcflow_ana.C $W/
  (cd $W && root -l -b -q "emcflow_ana.C+(\"$BASE/emcflow/$t/TREE_EMCFLOW_${t}-*.root\", \"$BASE/emcflow/merged/ana_stitched_${t}.root\", $w, $lo, $hi)" 2>&1 | grep "emcflow_ana:\|rror")
elif [ "$1" = "stitchmerge" ]; then
  hadd -f $BASE/emcflow/merged/ana_stitched.root $BASE/emcflow/merged/ana_stitched_{Detroit,Jet10,Jet15,Jet20,Jet30,Jet40,Jet50}.root > /dev/null || exit 1
  W=$(mktemp -d); cp $D/macros/emcflow_plot.C $W/
  (cd $W && root -l -b -q "emcflow_plot.C+(\"$BASE/emcflow/merged/ana_stitched.root\", \"$D/pdfs/emcflow_stitched.pdf\", \"PYTHIA8 jets (stitched) + HIJING\")" 2>&1 | grep "wrote")
  # stitching and embedding QA across the samples (qa_<t>.root of the merge step)
  cp $D/macros/embed_summary_plot.C $W/
  (cd $W && root -l -b -q "embed_summary_plot.C+(\"$BASE/emcflow/merged\", \"$D/output/xsec_embed.txt\", \"$D/pdfs/embed_summary.pdf\")" 2>&1 | grep "wrote")
else
  echo "usage: run_emcflow_chain.sh submit|merge|stitch <trigger>|stitchmerge"
fi
