#!/bin/bash
# One embedding job: PYTHIA8 <trigger> jets embedded into 100 events (half a segment) of the central run-31 HIJING G4Hits
# through macros/embed/Fun4All_EmbedCalo.C; one output DST per job.
#   $1 = trigger (Jet10 ... Jet50, Detroit)   $2 = HIJING segment   $3 = half (0: events 0-99, 1: events 100-199)
#   $4 = output base directory (default /sphenix/tg/tg01/jets/tmengel/hijing_emb)   $5 = events (default 100)
# Environment: EMBED_TRACKING (true/false, tracking volumes in the PYTHIA Geant4), EMBED_DOWNSCALE (verbosity)
INSTALLDIR="/sphenix/user/tmengel/flowSub/install"
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.15
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR
TRIGGER="$1"; SEG="$2"; HALF="${3:-0}"; OUTBASE="${4:-/sphenix/tg/tg01/jets/tmengel/hijing_emb}"; NEV="${5:-100}"
TRK="${EMBED_TRACKING:-true}"; DS="${EMBED_DOWNSCALE:-100}"; SKIP=$((HALF * 100))
[ -z "$TRIGGER" ] || [ -z "$SEG" ] && { echo "usage: embedcalo.sh <trigger> <segment> [half] [outbase] [nEvents]"; exit 1; }
OUTDIR="$OUTBASE/$TRIGGER"; mkdir -p "$OUTDIR"
OUTFILE="$OUTDIR/DST_EMBEDCALO_${TRIGGER}_sHijing_0_20fm-0000000031-$(printf %06d "$SEG")-${HALF}.root"
if [ -s "$OUTFILE" ]; then echo "$OUTFILE exists, nothing to do"; exit 0; fi
WORK=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$WORK" || exit 1
cp /sphenix/user/tmengel/flowSub/macros/embed/Fun4All_EmbedCalo.C .
echo "==== $(date) host $(hostname) trigger $TRIGGER segment $SEG half $HALF (skip $SKIP) events $NEV -> $OUTFILE"
root.exe -l -b -q "Fun4All_EmbedCalo.C(${NEV}, \"${TRIGGER}\", ${SEG}, 1, \"${WORK}/out.root\", \"/sphenix/lustre01/sphnxpro/mdc2/shijing_hepmc/fm_0_20/g4hits/run0031\", \"/sphenix/lustre01/sphnxpro/mdc2/files\", \"/sphenix/lustre01/sphnxpro/mdc2/shijing_hepmc/fm_0_20/nopileup\", \"/sphenix/tg/tg01/jets/tmengel/hijing_emb/mbdepd\", ${TRK}, ${DS}, ${SKIP})" 2>&1 \
    | grep -v "PYTHIA Event Listing\|^ *no  *id  *name\|^ \+[0-9]\+ \+-\?[0-9]\+ \+[A-Za-z(]"
STATUS=${PIPESTATUS[0]}
if [ $STATUS -ne 0 ] || [ ! -s "$WORK/out.root" ]; then echo "Error: Fun4All exit $STATUS, no output"; rm -f "$WORK/out.root"; exit 1; fi
mv "$WORK/out.root" "$OUTFILE" && echo "==== $(date) Job completed successfully: $OUTFILE"
