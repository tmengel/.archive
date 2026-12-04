#!/bin/bash
# One step of the distributed stitching (driven by run_stitch_chain.sh):
#   stitch_part.sh xsec   <tag> <sample> <first> <n>    -> output/xsec_parts_<tag>/xsec_jet<sample>_<first>.txt
#   stitch_part.sh stitch <tag> <sample> <first> <n> [e10:e20:e30] -> <tree dir>/jets_stitched/parts/part_jet<sample>_<first>.root
#   stitch_part.sh merge  <tag>                         -> <tree dir>/jets_stitched/TREE_UECOMP_jets_stitched.root
#   stitch_part.sh rawhist <tag> <sample> <first> <n>  -> output/rawhist_<tag>/raw_jet<sample>_<first>.root (page 4 input)
#   stitch_part.sh pthat  <tag> <sample> <first> <n>    -> output/pthat_<tag>/pthat_jet<sample>_<first>.root (pT-hat diagnostic)
#   stitch_part.sh plot   <tag>                         -> pdfs/truth_spectra.pdf only (merged file + rawhist outputs)
# (release pinned to new.15: bin/uecomp_xsec is linked against it)
MODE="$1"
TAG="$2"
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.15
TREEDIR=/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/${TAG}
OUTDIR=${TREEDIR}/jets_stitched
XSEC=${XSECFILE:-$D/output/xsec_${TAG}.txt}   # XSECFILE: optional override (e.g. a rescaled cross-section file)
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}
cd "$WORK" || exit 1

case "$MODE" in
  xsec)
    SAMPLE="$3"; FIRST="$4"; N="$5"
    mkdir -p "$D/output/xsec_parts_${TAG}"
    OUT="$D/output/xsec_parts_${TAG}/xsec_jet${SAMPLE}_$(printf %05d "$FIRST").txt"
    "$D/bin/uecomp_xsec" "$FIRST" "$N" "$OUT.tmp" "$SAMPLE" "$TREEDIR" 2>&1 | grep -v TStreamerInfo
    [ -s "$OUT.tmp" ] || { echo "Error: uecomp_xsec failed"; exit 1; }
    mv "$OUT.tmp" "$OUT"
    ;;
  stitch)
    SAMPLE="$3"; FIRST="$4"; N="$5"
    mkdir -p "$OUTDIR/parts"
    OUT="$OUTDIR/parts/part_jet${SAMPLE}_$(printf %05d "$FIRST").root"
    cp "$D/macros/stitch_jets.C" .
    EDGES=$(echo "${6:-10:20:30}" | sed "s/:/, /g")   # optional 6th argument: Jet10:Jet20:Jet30 lower edges (GeV)
    root -l -b -q "stitch_jets.C+(\"${TREEDIR}\", \"${XSEC}\", \"${OUT}.tmp\", ${FIRST}, ${N}, 1.1, ${SAMPLE}, ${EDGES})" || { echo "Error: stitch_jets failed"; exit 1; }
    mv "${OUT}.tmp" "$OUT"
    ;;
  merge)
    cp "$D/macros/merge_parts.C" "$D/macros/plot_truth_spectra.C" .
    root -l -b -q "merge_parts.C+(\"${OUTDIR}/TREE_UECOMP_jets_stitched.root\", \"${OUTDIR}/parts\", \"${XSEC}\")" || { echo "Error: merge failed"; exit 1; }
    cp "$XSEC" "$OUTDIR/"
    ;;
  rawhist)
    SAMPLE="$3"; FIRST="$4"; N="$5"
    mkdir -p "$D/output/rawhist_${TAG}"
    OUT="$D/output/rawhist_${TAG}/raw_jet${SAMPLE}_$(printf %05d "$FIRST").root"
    cp "$D/macros/raw_lead_hist.C" .
    root -l -b -q "raw_lead_hist.C+(\"${TREEDIR}\", ${SAMPLE}, ${FIRST}, ${N}, \"${OUT}.tmp\")" || { echo "Error: raw_lead_hist failed"; exit 1; }
    mv "${OUT}.tmp" "$OUT"
    ;;
  pthat)
    SAMPLE="$3"; FIRST="$4"; N="$5"
    mkdir -p "$D/output/pthat_${TAG}"
    OUT="$D/output/pthat_${TAG}/pthat_jet${SAMPLE}_$(printf %05d "$FIRST").root"
    "$D/bin/pthat_diag" "$TREEDIR" "$SAMPLE" "$FIRST" "$N" "${OUT}.tmp" 2>&1 | grep -v "TStreamerInfo"
    [ -s "${OUT}.tmp" ] || { echo "Error: pthat_diag failed"; exit 1; }
    mv "${OUT}.tmp" "$OUT"
    ;;
  plot)
    cp "$D/macros/plot_truth_spectra.C" .
    root -l -b -q "plot_truth_spectra.C+(\"${OUTDIR}/TREE_UECOMP_jets_stitched.root\", \"${TREEDIR}\", \"${XSEC}\", \"$D/pdfs/truth_spectra.pdf\", 0, 15000, \"$D/output/rawhist_${TAG}\")" \
      || { echo "Error: plotting failed"; exit 1; }
    ;;
  *)
    echo "usage: $0 xsec|stitch <tag> <sample> <first> <n>  |  $0 merge <tag>"; exit 1 ;;
esac
echo "Job completed successfully"
