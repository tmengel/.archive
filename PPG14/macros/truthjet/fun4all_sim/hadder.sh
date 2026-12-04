#!/bin/bash

### Read input DST path ###
LIST="$1"
OUTDIR="$2"

#!/bin/bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new

BASENAME=$(basename "$LIST" .list)
OUTFILE="${OUTDIR}/${BASENAME}.root"

echo "Merging files from $LIST into $OUTFILE"

hadd -k -f "$OUTFILE" $(cat "$LIST")
EXITCODE=$?
if [ $EXITCODE -ne 0 ]; then
    echo "Error: Fun4All_Run2AuAu.C failed with exit code $EXITCODE"
    exit $EXITCODE
fi
echo "Execution completed successfully"
