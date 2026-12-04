#!/bin/bash
# Submit the embedding production for one trigger: nJobs jobs of segPerJob HIJING segments (200 events each),
# starting at firstSegment, in condor submissions of at most 15000 jobs.
#   ./submit_embedcalo.sh <trigger> [nJobs=5000] [firstSegment=0] [segPerJob=5]
TRIGGER="$1"; NJOBS="${2:-5000}"; FIRST="${3:-0}"; SPJ="${4:-5}"
[ -z "$TRIGGER" ] && { echo "usage: submit_embedcalo.sh <trigger> [nJobs] [firstSegment] [segPerJob]"; exit 1; }
cd /sphenix/user/tmengel/flowSub/condor || exit 1
mkdir -p logs/embedcalo/$TRIGGER
MAX=15000
SUBMITTED=0
while [ $SUBMITTED -lt $NJOBS ]; do
    N=$((NJOBS - SUBMITTED)); [ $N -gt $MAX ] && N=$MAX
    F=$((FIRST + SUBMITTED * SPJ))
    condor_submit embedcalo.job -a "trigger=$TRIGGER" -a "firstSegment=$F" -a "segPerJob=$SPJ" -a "nJobs=$N" | tail -1
    SUBMITTED=$((SUBMITTED + N))
done
echo "$TRIGGER: $SUBMITTED jobs, segments $FIRST-$((FIRST + NJOBS * SPJ - 1))"
