#!/bin/bash
# EmcFlowTree + EmbedQA (macros/embed/Fun4All_EmcFlow.C) on one or more embedding DSTs of one trigger, one root
# process per DST (the segment number comes from the file name).
#   $1 = trigger   $2.. = <segment>:<half> items (half 0/1; a bare <segment> means half 0)
#   DSTBASE / OUTBASE environment variables override the default directories.
INSTALLDIR="/sphenix/user/tmengel/flowSub/install"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.15
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR
TRIGGER="$1"; shift
DSTBASE="${DSTBASE:-/sphenix/tg/tg01/jets/tmengel/hijing_emb}"; OUTBASE="${OUTBASE:-/sphenix/tg/tg01/jets/tmengel/hijing_emb/emcflow}"
[ -z "$TRIGGER" ] || [ $# -eq 0 ] && { echo "usage: emcflow.sh <trigger> <segment>[:<half>] ..."; exit 1; }
OUTDIR="$OUTBASE/$TRIGGER"; QADIR="$OUTBASE/qa/$TRIGGER"; mkdir -p "$OUTDIR" "$QADIR"
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$WORK" || exit 1
cp /sphenix/user/tmengel/flowSub/macros/embed/Fun4All_EmcFlow.C .
NFAIL=0
for item in "$@"; do
  SEG=$(printf %06d "${item%%:*}"); HALF="${item#*:}"; [ "$HALF" = "$item" ] && HALF=0
  IN="$DSTBASE/$TRIGGER/DST_EMBEDCALO_${TRIGGER}_sHijing_0_20fm-0000000031-${SEG}-${HALF}.root"
  OUT="$OUTDIR/TREE_EMCFLOW_${TRIGGER}-${SEG}-${HALF}.root"
  QA="$QADIR/QA_EMBED_${TRIGGER}-${SEG}-${HALF}.root"
  [ -s "$IN" ] || { echo "Error: input $IN missing"; NFAIL=$((NFAIL + 1)); continue; }
  if [ -s "$OUT" ] && [ -s "$QA" ]; then echo "$OUT exists, nothing to do"; continue; fi
  rm -f out.root qa.root
  /usr/bin/time -f "elapsed %e s, max RSS %M kB" root.exe -l -b -q "Fun4All_EmcFlow.C(0, \"${IN}\", \"${WORK}/out.root\", \"${WORK}/qa.root\")" 2>&1 | grep -v "Fun4AllServer::process_event"
  STATUS=${PIPESTATUS[0]}
  if [ $STATUS -ne 0 ] || [ ! -s out.root ] || [ ! -s qa.root ]; then echo "Error: Fun4All exit $STATUS on $IN"; rm -f out.root qa.root; NFAIL=$((NFAIL + 1)); continue; fi
  mv out.root "$OUT" && mv qa.root "$QA" && echo "Job completed successfully: $OUT"
done
[ $NFAIL -eq 0 ] || { echo "Error: $NFAIL item(s) failed"; exit 1; }
