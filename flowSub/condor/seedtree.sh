#!/bin/bash
# Seed trees of the iterative and the jstg03 rho subtraction (macros/embed/Fun4All_SeedTree_Sim.C) in the jstg03
# environment, one root process per DST.
#   $1 = sample   $2.. = <segment>:<half> items
source /sphenix/user/tmengel/jstg03/setup.sh > /dev/null 2>&1
export ROOT_INCLUDE_PATH=/sphenix/user/tmengel/jstg03/src/macros/common:${ROOT_INCLUDE_PATH}
P=/sphenix/user/tmengel/jstg03/calibrations/rho_ue_calib_prod_v1/mb_hijing31_std_v1
TRIGGER="$1"; shift
DSTBASE=/sphenix/tg/tg01/jets/tmengel/hijing_emb; OUTDIR=$DSTBASE/seeds/$TRIGGER; mkdir -p "$OUTDIR"
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$WORK" || exit 1
cp /sphenix/user/tmengel/flowSub/macros/embed/Fun4All_SeedTree_Sim.C .
NFAIL=0
for item in "$@"; do
  SEG=$(printf %06d "${item%%:*}"); HALF="${item#*:}"
  IN="$DSTBASE/$TRIGGER/DST_EMBEDCALO_${TRIGGER}_sHijing_0_20fm-0000000031-${SEG}-${HALF}.root"
  OUT="$OUTDIR/TREE_SEEDS_${TRIGGER}-${SEG}-${HALF}.root"
  [ -s "$IN" ] || { echo "Error: input $IN missing"; NFAIL=$((NFAIL + 1)); continue; }
  if [ -s "$OUT" ]; then echo "$OUT exists, nothing to do"; continue; fi
  rm -f out.root
  /usr/bin/time -f "elapsed %e s, max RSS %M kB" root.exe -l -b -q "Fun4All_SeedTree_Sim.C(0, \"${IN}\", \"${WORK}/out.root\", \"$P/rho_ue_payload.root\", \"$P/smap_payload.root\")" 2>&1 | grep -E "elapsed|Done4All|missing seed|rror"
  STATUS=${PIPESTATUS[0]}
  if [ $STATUS -ne 0 ] || [ ! -s out.root ]; then echo "Error: exit $STATUS on $IN"; rm -f out.root; NFAIL=$((NFAIL + 1)); continue; fi
  mv out.root "$OUT" && echo "Job completed successfully: $OUT"
done
[ $NFAIL -eq 0 ] || { echo "Error: $NFAIL item(s) failed"; exit 1; }
