#!/bin/bash
# Submit Fun4All_UEComp_Sim.C (seeds, UE and v2 of the iterative, per-layer rho and CaloFlow methods,
# with truth) over a range of segments of every sample: one condor cluster of uecomp_sim.job each.
#
#   ./submit_uecomp_all.sh <versionTag> [--submit]
#
# Without --submit it only checks what would be queued (condor_submit -dry-run). Output goes to
# /sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/<tag>/<sample>/TREE_UECOMP_<sample>-NNNNN.root, logs to
# logs/uecomp_sim/<tag>_<sample>/. Each job runs SEGPERJOB segments (default 10) one after the other.
# Environment: SAMPLES (mb jet10 jet20 jet30), FIRSTSEG (0), NSEG (1000), SEGPERJOB (10),
# ITERFLOW (3 = HIJetReco do_flow of the nominal iterative chain), e.g.
#   SAMPLES="jet30" NSEG=20 SEGPERJOB=10 ./submit_uecomp_all.sh test_tag --submit
# Size: ~30 kB/event for the embedded samples (half of it the embedded tower energies), ~15 kB for MB;
# one segment = 200 events.

TAG=""
SUBMIT=0
for a in "$@"; do
    case "$a" in
        --submit) SUBMIT=1 ;;
        *) TAG="$a" ;;
    esac
done
if [ -z "$TAG" ]; then
    echo "usage: $0 <versionTag> [--submit]"
    exit 1
fi

SAMPLES="${SAMPLES:-mb jet10 jet20 jet30}"
FIRSTSEG="${FIRSTSEG:-0}"
NSEG="${NSEG:-1000}"
SEGPERJOB="${SEGPERJOB:-10}"
ITERFLOW="${ITERFLOW:-3}"
NJOBS=$(( (NSEG + SEGPERJOB - 1) / SEGPERJOB ))

CONDORDIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "$CONDORDIR" || exit 1

echo "tag ${TAG}: samples [${SAMPLES}], segments ${FIRSTSEG}-$((FIRSTSEG + NSEG - 1)), ${SEGPERJOB} per job = ${NJOBS} jobs each, iterative do_flow ${ITERFLOW}"
[ $SUBMIT -eq 0 ] && echo "(dry run -- add --submit to queue the jobs)"

for sample in $SAMPLES; do
    logdir="logs/uecomp_sim/${TAG}_${sample}_from${FIRSTSEG}"
    args=( -a "versionTag = ${TAG}" -a "sample = ${sample}" -a "iterFlow = ${ITERFLOW}"
           -a "firstSegment = ${FIRSTSEG}" -a "nSegments = ${NSEG}"
           -a "segPerJob = ${SEGPERJOB}" -a "nJobs = ${NJOBS}" )
    if [ $SUBMIT -eq 1 ]; then
        mkdir -p "$logdir"
        echo "== ${sample}"
        condor_submit uecomp_sim.job "${args[@]}" || { echo "condor_submit failed for ${sample}"; exit 1; }
    else
        dry=$(mktemp)
        condor_submit -dry-run "$dry" uecomp_sim.job "${args[@]}" > /dev/null || { echo "dry run failed for ${sample}"; rm -f "$dry"; exit 1; }
        echo "== ${sample}: $(grep -c "^Arguments" "$dry") jobs, $(grep -m1 "^Arguments" "$dry") ... $(grep "^Arguments" "$dry" | tail -1), logs in ${logdir}"
        rm -f "$dry"
    fi
done
