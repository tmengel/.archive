#!/bin/bash
# PYTHIA-only reco jets + truth jets (macros/embed/Fun4All_PyReco.C) for embedding DSTs of one sample, one root
# process per DST.
#   $1 = sample   $2.. = <segment>:<half> items
#   DSTBASE / OUTBASE environment variables override the default directories.
INSTALLDIR="/sphenix/user/tmengel/flowSub/install"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.15
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR
TRIGGER="$1"; shift
DSTBASE="${DSTBASE:-/sphenix/tg/tg01/jets/tmengel/hijing_emb}"; OUTBASE="${OUTBASE:-/sphenix/tg/tg01/jets/tmengel/hijing_emb/pyreco}"
[ -z "$TRIGGER" ] || [ $# -eq 0 ] && { echo "usage: pyreco.sh <sample> <segment>[:<half>] ..."; exit 1; }
OUTDIR="$OUTBASE/$TRIGGER"; mkdir -p "$OUTDIR"
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$WORK" || exit 1
cp /sphenix/user/tmengel/flowSub/macros/embed/Fun4All_PyReco.C .
NFAIL=0
for item in "$@"; do
  SEG=$(printf %06d "${item%%:*}"); HALF="${item#*:}"; [ "$HALF" = "$item" ] && HALF=0
  IN="$DSTBASE/$TRIGGER/DST_EMBEDCALO_${TRIGGER}_sHijing_0_20fm-0000000031-${SEG}-${HALF}.root"
  OUT="$OUTDIR/TREE_PYRECO_${TRIGGER}-${SEG}-${HALF}.root"
  [ -s "$IN" ] || { echo "Error: input $IN missing"; NFAIL=$((NFAIL + 1)); continue; }
  if [ -s "$OUT" ]; then echo "$OUT exists, nothing to do"; continue; fi
  rm -f out.root
  /usr/bin/time -f "elapsed %e s, max RSS %M kB" root.exe -l -b -q "Fun4All_PyReco.C(0, \"${IN}\", \"${WORK}/out.root\")" 2>&1 | grep -v "Fun4AllServer::process_event"
  STATUS=${PIPESTATUS[0]}
  if [ $STATUS -ne 0 ] || [ ! -s out.root ]; then echo "Error: Fun4All exit $STATUS on $IN"; rm -f out.root; NFAIL=$((NFAIL + 1)); continue; fi
  mv out.root "$OUT" && echo "Job completed successfully: $OUT"
done
[ $NFAIL -eq 0 ] || { echo "Error: $NFAIL item(s) failed"; exit 1; }
