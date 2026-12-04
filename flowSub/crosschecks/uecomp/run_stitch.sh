#!/bin/bash
# Stitch the Jet10/20/30 UECompTree samples of one tag into one weighted tree (condor job or interactive).
#   ./run_stitch.sh <tag> [firstSegment] [nSegments]
# 1. bin/uecomp_xsec: sigma_eff per sample from the PHGenIntegral run node of the segments used
#    -> output/xsec_<tag>.txt
# 2. macros/stitch_jets.C -> /sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/<tag>/jets_stitched/TREE_UECOMP_jets_stitched.root
# (release pinned to new.15: bin/uecomp_xsec is linked against it)
TAG="${1:?usage: run_stitch.sh <tag> [first] [n]}"
FIRST="${2:-0}"
NSEG="${3:-1000}"
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.15

TREEDIR=/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/${TAG}
OUTDIR=${TREEDIR}/jets_stitched
mkdir -p "$OUTDIR" "$D/output"
XSEC=$D/output/xsec_${TAG}.txt

echo "==== cross sections, segments ${FIRST}-$((FIRST + NSEG - 1))"
"$D/bin/uecomp_xsec" "$FIRST" "$NSEG" "$XSEC" 2>&1 | grep -v "TStreamerInfo" || { echo "Error: uecomp_xsec failed"; exit 1; }

echo "==== stitching"
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cp "$D/macros/stitch_jets.C" "$WORK/" && cd "$WORK" || exit 1
root -l -b -q "stitch_jets.C+(\"${TREEDIR}\", \"${XSEC}\", \"${OUTDIR}/TREE_UECOMP_jets_stitched.root\", ${FIRST}, ${NSEG})" \
  || { echo "Error: stitch_jets failed"; exit 1; }
cp "$XSEC" "$OUTDIR/"
echo "Job completed successfully"
