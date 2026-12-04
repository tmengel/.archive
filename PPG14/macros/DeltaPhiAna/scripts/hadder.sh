#!/bin/bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new

INLIST="$1"
OUTDIR="$2"
mkdir -p "$OUTDIR"
cd "$OUTDIR" || { echo "Cannot change to output directory $OUTDIR"; exit 1; }

BASENAME=$(basename "$INLIST" ".list")
HADDOUT="${OUTDIR}/${BASENAME}.root"
echo "Hadding files from list: $INLIST"
echo "Output file: $HADDOUT"

hadd -k -f "$HADDOUT" $(cat "$INLIST")
EXITCODE=$?
if [[ $EXITCODE -ne 0 ]]; then
    echo "ERROR: hadd execution failed with exit code $EXITCODE"
else
    echo "Executed successfully."
fi
exit "$EXITCODE"









