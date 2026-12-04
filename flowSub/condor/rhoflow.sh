#!/bin/bash
# Rho + EMCal flow subtraction next to the jstg03 subtractions (macros/embed/Fun4All_RhoFlow_Sim.C, flowSub/src/rhoflow
# in install_rhoflow) in the jstg03 environment, one root process per DST; the random-cone seed of condor/kin.sh (cksum
# of the input path), so the cones are those of the jstg03 JetPerf trees.
#   $1 = sample   $2.. = <segment>:<half> items
source /sphenix/user/tmengel/jstg03/setup.sh > /dev/null 2>&1
R=/sphenix/user/tmengel/flowSub/install_rhoflow
export LD_LIBRARY_PATH=$R/lib:${LD_LIBRARY_PATH}
export ROOT_INCLUDE_PATH=/sphenix/user/tmengel/jstg03/src/macros/common:$R/include:${ROOT_INCLUDE_PATH}
P=/sphenix/user/tmengel/jstg03/calibrations/rho_ue_calib_prod_v1/mb_hijing31_std_v1
TRIGGER="$1"; shift
DSTBASE=/sphenix/tg/tg01/jets/tmengel/hijing_emb; OUTDIR=$DSTBASE/rhoflow/$TRIGGER; mkdir -p "$OUTDIR"
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$WORK" || exit 1
cp /sphenix/user/tmengel/flowSub/macros/embed/Fun4All_RhoFlow_Sim.C .
NFAIL=0
for item in "$@"; do
  SEG=$(printf %06d "${item%%:*}"); HALF="${item#*:}"
  IN="$DSTBASE/$TRIGGER/DST_EMBEDCALO_${TRIGGER}_sHijing_0_20fm-0000000031-${SEG}-${HALF}.root"
  OUT="$OUTDIR/RHOFLOW_${TRIGGER}-${SEG}-${HALF}.root"
  [ -s "$IN" ] || { echo "Error: input $IN missing"; NFAIL=$((NFAIL + 1)); continue; }
  if [ -s "$OUT" ] && [ -s "${OUT%.root}_qn.root" ]; then echo "$OUT exists, nothing to do"; continue; fi
  SEED=$(echo "${IN}" | cksum | cut -d' ' -f1)
  rm -f out.root out_qn.root
  /usr/bin/time -f "elapsed %e s, max RSS %M kB" root.exe -l -b -q "Fun4All_RhoFlow_Sim.C(0, \"${IN}\", \"${WORK}/out.root\", \"$P/rho_ue_payload.root\", \"$P/smap_payload.root\", ${SEED})" 2>&1 | grep -E "elapsed|Done4All|::End - EMCal flow|clamped to 0|rror"
  STATUS=${PIPESTATUS[0]}
  if [ $STATUS -ne 0 ] || [ ! -s out.root ] || [ ! -s out_qn.root ]; then echo "Error: exit $STATUS on $IN"; rm -f out.root out_qn.root; NFAIL=$((NFAIL + 1)); continue; fi
  mv out_qn.root "${OUT%.root}_qn.root" && mv out.root "$OUT" && echo "Job completed successfully: $OUT"
done
[ $NFAIL -eq 0 ] || { echo "Error: $NFAIL item(s) failed"; exit 1; }
