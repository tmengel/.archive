#!/bin/bash
# Follow-up of the data reconstruction: wait for its condor cluster, check every segment succeeded,
# submit the data analysis, wait for it, then merge all samples and make the summary.
#   $1 = condor cluster of the data reconstruction   $2 = tag   $3 = data sample (data54912)   $4 = segments (25)
# Run detached on the submit node (it only sleeps and polls):
#   setsid nohup ./caloflow_data_chain.sh <cluster> <tag> data54912 25 > logs/caloflow_chain_<tag>.log 2>&1 &
CLUSTER="$1"; TAG="$2"; SAMPLE="${3:-data54912}"; NSEG="${4:-25}"
RUN="${SAMPLE#data}"
cd "$(dirname "${BASH_SOURCE[0]}")" || exit 1
say() { echo "$(date '+%F %T') $*"; }

wait_cluster() {
    while [ "$(condor_q "$1" -af ClusterId 2>/dev/null | wc -l)" -gt 0 ]; do
        if [ "$(condor_q "$1" -af JobStatus 2>/dev/null | grep -c '^5$')" -gt 0 ]; then say "cluster $1 has held jobs"; fi
        sleep 300
    done
}

say "waiting for data reconstruction cluster ${CLUSTER}"
wait_cluster "$CLUSTER"
ok=$(grep -l "Job completed successfully" logs/caloflow_data/${TAG}/${RUN}/*.out 2>/dev/null | wc -l)
say "data reconstruction done: ${ok} of ${NSEG} jobs succeeded"
if [ "$ok" -ne "$NSEG" ]; then
    say "Error: not all data jobs succeeded; failed logs:"
    grep -L "Job completed successfully" logs/caloflow_data/${TAG}/${RUN}/*.out
    exit 1
fi

say "submitting the ${SAMPLE} analysis"
out=$(SAMPLES="${SAMPLE}" DATA_NSEG="${NSEG}" ./submit_caloflow_ana.sh "$TAG" --submit 2>&1)
echo "$out"
acl=$(echo "$out" | grep -o "submitted to cluster [0-9]*" | grep -o "[0-9]*$")
[ -n "$acl" ] || { say "Error: analysis submission failed"; exit 1; }
wait_cluster "$acl"
ok=$(for i in $(seq 0 $((NSEG - 1))); do grep -l "Job completed successfully" logs/caloflow_ana/${TAG}/ana_${SAMPLE}-${i}.out 2>/dev/null; done | wc -l)
say "data analysis done: ${ok} of ${NSEG} jobs succeeded"

say "merging all samples"
./caloflow_ana_merge.sh "$TAG" "mb:150,jet10:150,jet20:150,jet30:150,${SAMPLE}:${NSEG}"
say "chain finished (exit $?)"
