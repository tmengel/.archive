#!/bin/bash
# Merge the CaloFlow performance histograms per sample and make the summary.
#   $1 = CaloFlow campaign tag
#   $2 = samples, comma-separated (default mb,jet10,jet20,jet30)
#   $3 = expected job outputs per sample (default 150); a sample can override it as sample:n in $2
# Output: .../caloflow/<tag>/ana/HISTS_CALOFLOW_ANA_<sample>.root and
#         flowSub/results/caloflow_<tag>/caloflow_ana.{pdf,txt}

INSTALLDIR="/sphenix/user/tmengel/flowSub/install"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

TAG="$1"
SAMPLES="$(echo "${2:-mb,jet10,jet20,jet30}" | tr ',' ' ')"
NEXPECT="${3:-150}"
ANADIR="/sphenix/tg/tg01/jets/tmengel/ppg14/caloflow/${TAG}/ana"
RESDIR="/sphenix/user/tmengel/flowSub/results/caloflow_${TAG}"
mkdir -p "$RESDIR"

STATUS=0
for entry in $SAMPLES; do
    s="${entry%%:*}"
    expect="$NEXPECT"
    [ "$entry" != "$s" ] && expect="${entry##*:}"
    files=( "${ANADIR}/${s}"/HISTS_CALOFLOW_ANA_${s}-*.root )
    n=${#files[@]}
    [ -e "${files[0]}" ] || n=0
    echo "${s}: ${n} of ${expect} job outputs"
    if [ "$n" -ne "$expect" ]; then
        echo "Error: ${s} has ${n} job outputs, expected ${expect}"
        STATUS=1
    fi
    if [ "$n" -gt 0 ]; then
        hadd -f -k "${ANADIR}/HISTS_CALOFLOW_ANA_${s}.root" "${files[@]}" > "${ANADIR}/hadd_${s}.log" 2>&1 \
            || { echo "Error: hadd failed for ${s}, see ${ANADIR}/hadd_${s}.log"; STATUS=1; }
    fi
done

root -l -b -q "/sphenix/user/tmengel/flowSub/tools/caloflow_ana_summary.C(\"${ANADIR}\", \"${RESDIR}/caloflow_ana\")" \
    || { echo "Error: summary failed"; STATUS=1; }

# data vs simulation summary for every merged data sample
for f in "${ANADIR}"/HISTS_CALOFLOW_ANA_data*.root; do
    [ -e "$f" ] || continue
    d="$(basename "$f" .root)"; d="${d#HISTS_CALOFLOW_ANA_}"
    root -l -b -q "/sphenix/user/tmengel/flowSub/tools/caloflow_data_summary.C(\"${ANADIR}\", \"${RESDIR}/caloflow_${d}\", \"${d}\")" \
        || { echo "Error: data summary failed for ${d}"; STATUS=1; }
done

# calo v2 with the truth-jet oracle, wrt Psi2^RP and the sEPD plane (MB and embedded sim)
root -l -b -q "/sphenix/user/tmengel/flowSub/tools/caloflow_v2_summary.C(\"${ANADIR}\", \"${RESDIR}/caloflow_v2_oracle\")" \
    || { echo "Error: v2 oracle summary failed"; STATUS=1; }

# one sample at a time, number-weighted HIJING truth as the reference
for s in mb jet30; do
    [ -e "${ANADIR}/HISTS_CALOFLOW_ANA_${s}.root" ] || continue
    root -l -b -q "/sphenix/user/tmengel/flowSub/tools/caloflow_v2_sample.C(\"${ANADIR}\", \"${RESDIR}/caloflow_v2_${s}\", \"${s}\")" \
        || { echo "Error: v2 summary failed for ${s}"; STATUS=1; }
done

# exclusion (jet masking) diagnostics: simulation and the first data sample, if any
dsel=""
for f in "${ANADIR}"/HISTS_CALOFLOW_ANA_data*.root; do
    [ -e "$f" ] && { dsel="$(basename "$f" .root)"; dsel="${dsel#HISTS_CALOFLOW_ANA_}"; break; }
done
root -l -b -q "/sphenix/user/tmengel/flowSub/tools/caloflow_exclusion_summary.C(\"${ANADIR}\", \"${RESDIR}/caloflow_exclusion\", \"${dsel:-none}\")" \
    || { echo "Error: exclusion summary failed"; STATUS=1; }

[ $STATUS -eq 0 ] && echo "Job completed successfully"
exit $STATUS
