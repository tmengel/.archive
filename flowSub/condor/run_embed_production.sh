#!/bin/bash
# Staged embedding production: for every trigger, nJobs jobs of 100 events (half a HIJING segment each, segments from
# firstSegment), submitted in stages of stageJobs per trigger whenever fewer than minQueue embedcalo jobs are queued.
#   nohup ./run_embed_production.sh > logs/embed_production.log 2>&1 &
# Edit TRIGGERS / NJOBS / STAGE below. Restarts are safe: jobs whose output exists exit immediately.
TRIGGERS="${TRIGGERS:-Jet10 Jet15 Jet20 Jet30 Jet40 Jet50 Detroit}"
NJOBS="${NJOBS:-19000}"          # per trigger (100 events each)
STAGE="${STAGE:-2000}"           # jobs per trigger per stage (7 triggers x 2000 = 14000 <= 15000 per submission round)
MINQUEUE="${MINQUEUE:-3000}"     # submit the next stage when fewer embedcalo jobs are idle + running
FIRSTSEG="${FIRSTSEG:-0}"
cd /sphenix/user/tmengel/flowSub/condor || exit 1
queued() { condor_q tmengel -constraint 'JobBatchName =?= "embedcalo_'"$1"'"' -af ClusterId 2>/dev/null | wc -l; }
declare -A DONE
for t in $TRIGGERS; do DONE[$t]=0; mkdir -p logs/embedcalo/$t; done
while :; do
  ALLDONE=1
  for t in $TRIGGERS; do
    [ ${DONE[$t]} -ge $NJOBS ] && continue
    ALLDONE=0
    Q=$(queued $t)
    if [ "$Q" -lt "$MINQUEUE" ]; then
      N=$((NJOBS - DONE[$t])); [ $N -gt $STAGE ] && N=$STAGE
      OUT=$(condor_submit embedcalo.job -a "trigger=$t" -a "firstSegment=$FIRSTSEG" -a "firstJob=${DONE[$t]}" -a "nJobs=$N" 2>&1 | tail -1)
      echo "$(date) $t: jobs ${DONE[$t]}-$((DONE[$t] + N - 1)) (queued before: $Q): $OUT"
      # advance only on a successful submission (a schedd authentication timeout once dropped a stage)
      echo "$OUT" | grep -q "job(s) submitted" && DONE[$t]=$((DONE[$t] + N))
    fi
  done
  [ $ALLDONE -eq 1 ] && break
  sleep 600
done
echo "$(date) all stages submitted"
