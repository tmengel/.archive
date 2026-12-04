#!/bin/bash
# Submit Fun4All_CaloFlow_Sim.C over every segment of every sample, once per Psi2 mode:
#   samples: mb jet10 jet20 jet30        Psi2: truth sepd calo
# = 12 condor clusters of caloflow_sim.job.
#
#   ./submit_caloflow_all.sh [versionTag] [--submit]
#
# Without --submit it only checks what would be queued (condor_submit -dry-run). Output goes to
# /sphenix/tg/tg01/jets/tmengel/ppg14/caloflow/<tag>/<sample>/psi2<psi2>/, logs to
# logs/caloflow_sim/<tag>_<sample>_psi2<psi2>/.
# Each job runs SEGPERJOB segments (default 10) one after the other.
# Override the lists or the range with SAMPLES, PSI2S, FIRSTSEG, NSEG, SEGPERJOB in the environment, e.g.
#   SAMPLES="mb jet30" PSI2S="truth" NSEG=100 ./submit_caloflow_all.sh test_tag --submit

TAG="v001_09232026"
SUBMIT=0
for a in "$@"; do
    case "$a" in
        --submit) SUBMIT=1 ;;
        *) TAG="$a" ;;
    esac
done

SAMPLES="${SAMPLES:-mb jet10 jet20 jet30}"
PSI2S="${PSI2S:-truth sepd calo}"
FIRSTSEG="${FIRSTSEG:-0}"
NSEG="${NSEG:-15000}"
SEGPERJOB="${SEGPERJOB:-10}"
NJOBS=$(( (NSEG + SEGPERJOB - 1) / SEGPERJOB ))

CONDORDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$CONDORDIR" || exit 1

echo "tag ${TAG}: samples [${SAMPLES}] x Psi2 [${PSI2S}], segments ${FIRSTSEG}-$((FIRSTSEG + NSEG - 1)), ${SEGPERJOB} per job = ${NJOBS} jobs each"
[ $SUBMIT -eq 0 ] && echo "(dry run -- add --submit to queue the jobs)"

for sample in $SAMPLES; do
    for psi2 in $PSI2S; do
        logdir="logs/caloflow_sim/${TAG}_${sample}_psi2${psi2}"
        args=( -a "versionTag = ${TAG}" -a "sample = ${sample}" -a "psi2 = ${psi2}"
               -a "firstSegment = ${FIRSTSEG}" -a "nSegments = ${NSEG}"
               -a "segPerJob = ${SEGPERJOB}" -a "nJobs = ${NJOBS}" )
        if [ $SUBMIT -eq 1 ]; then
            mkdir -p "$logdir"
            echo "== ${sample} / ${psi2}"
            condor_submit caloflow_sim.job "${args[@]}" || { echo "condor_submit failed for ${sample} / ${psi2}"; exit 1; }
        else
            dry=$(mktemp)
            condor_submit -dry-run "$dry" caloflow_sim.job "${args[@]}" > /dev/null || { echo "dry run failed for ${sample} / ${psi2}"; rm -f "$dry"; exit 1; }
            n=$(grep -c "^Arguments" "$dry")
            first=$(grep -m1 "^Arguments" "$dry")
            last=$(grep "^Arguments" "$dry" | tail -1)
            echo "== ${sample} / ${psi2}: ${n} jobs, ${first} ... ${last}, logs in ${logdir}"
            rm -f "$dry"
        fi
    done
done
