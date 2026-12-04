#!/bin/bash
# CaloFlow performance analysis: one condor cluster per sample, SEGPERJOB segments per job.
#
#   ./submit_caloflow_ana.sh [tag] [--submit]
#
# Builds build/caloflow_ana from tools/caloflow_ana.cc and, with --submit, submits the clusters
# (otherwise it only dry-runs them). Environment: SAMPLES (mb jet10 jet20 jet30), NSEG (15000),
# SEGPERJOB (100). Data samples (dataNNNNN) have sepd-mode trees and few segments: DATA_NSEG (25)
# segments, one per job.
# No DAG: this site requires condor user logs in /tmp/, and DAGMan refuses a node log in /tmp
# (DAGMAN_USE_STRICT), so a DAG aborts at start-up.
# When all jobs are done, merge and make the summary (a few minutes, fine on the login node):
#   ./caloflow_ana_merge.sh <tag> mb,jet10,jet20,jet30 <jobs per sample>
# or in batch: condor_submit caloflow_ana_merge.job -a "tag = <tag>"
# Results: flowSub/results/caloflow_<tag>/caloflow_ana.{pdf,txt}; histograms in
# /sphenix/tg/tg01/jets/tmengel/ppg14/caloflow/<tag>/ana/. Job output: logs/caloflow_ana/<tag>/.

TAG="v001_09232026"
SUBMIT=0
for a in "$@"; do
    case "$a" in
        --submit) SUBMIT=1 ;;
        *) TAG="$a" ;;
    esac
done
SAMPLES="${SAMPLES:-mb jet10 jet20 jet30}"
NSEG="${NSEG:-15000}"
SEGPERJOB="${SEGPERJOB:-100}"
NJOBS=$(( (NSEG + SEGPERJOB - 1) / SEGPERJOB ))

FLOWSUB="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
CONDORDIR="${FLOWSUB}/condor"
source "${FLOWSUB}/setup.sh" > /dev/null 2>&1

TREEDIR="/sphenix/tg/tg01/jets/tmengel/ppg14/caloflow/${TAG}"
if [ ! -d "${TREEDIR}" ]; then
    echo "Error: no CaloFlow trees for tag ${TAG} (${TREEDIR})"
    exit 1
fi

mkdir -p "${FLOWSUB}/build"
g++ -O2 -std=c++17 -Wall -Wextra $(root-config --cflags) "${FLOWSUB}/tools/caloflow_ana.cc" \
    -o "${FLOWSUB}/build/caloflow_ana" $(root-config --libs) || { echo "Error: caloflow_ana did not build"; exit 1; }
echo "built ${FLOWSUB}/build/caloflow_ana"
echo "tag ${TAG}: samples [${SAMPLES}], ${NJOBS} jobs x ${SEGPERJOB} segments each"

cd "$CONDORDIR" || exit 1
mkdir -p "logs/caloflow_ana/${TAG}"
MERGELIST=""
for s in $SAMPLES; do
    if [[ "$s" == data* ]]; then
        njobs="${DATA_NSEG:-25}"
        args=( -a "tag = ${TAG}" -a "sample = ${s}" -a "segPerJob = 1" -a "nJobs = ${njobs}" -a "mode = sepd" )
    else
        njobs="${NJOBS}"
        args=( -a "tag = ${TAG}" -a "sample = ${s}" -a "segPerJob = ${SEGPERJOB}" -a "nJobs = ${NJOBS}" )
    fi
    MERGELIST="${MERGELIST:+${MERGELIST},}${s}:${njobs}"
    if [ $SUBMIT -eq 1 ]; then
        echo "== ${s}"
        condor_submit caloflow_ana.job "${args[@]}" || { echo "condor_submit failed for ${s}"; exit 1; }
    else
        dry=$(mktemp)
        condor_submit -dry-run "$dry" caloflow_ana.job "${args[@]}" > /dev/null || { echo "dry run failed for ${s}"; rm -f "$dry"; exit 1; }
        echo "${s}: $(grep -c '^Arguments' "$dry") jobs, $(grep -m1 '^Arguments' "$dry") ... $(grep '^Arguments' "$dry" | tail -1)"
        rm -f "$dry"
    fi
done
[ $SUBMIT -eq 0 ] && echo "(dry run -- add --submit to submit)"
echo "when done: ./caloflow_ana_merge.sh ${TAG} ${MERGELIST}"
