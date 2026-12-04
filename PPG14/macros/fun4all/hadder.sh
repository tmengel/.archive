#!/bin/bash

### Read input DST path ###
LIST="$1"
OUTDIR="$2"
RUN="$3"

#!/bin/bash
source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export INSTALLDIR="/sphenix/user/tmengel/PPG14/install"
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

OUTFILE="${OUTDIR}/${RUN}.root"
echo "Merging files from $LIST into $OUTFILE"

hadd -k -f "$OUTFILE" $(cat "$LIST")
EXITCODE=$?
if [ $EXITCODE -ne 0 ]; then
    echo "Error: Fun4All_Run2AuAu.C failed with exit code $EXITCODE"
    exit $EXITCODE
fi
echo "Execution completed successfully"
