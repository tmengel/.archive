#!/bin/bash
# jes_fill.C for one block: $1 sample  $2 first DST index  $3 n DSTs  $4 weight  $5 lead lo  $6 lead hi  $7 output
# [$8 tree source: perf (default) or rhoflow]
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$W" || exit 1
cp $D/macros/jes_fill.C .
root -l -b -q "jes_fill.C+(\"$1\", $2, $3, \"$W/out.root\", $4, $5, $6, 5, \"${8:-perf}\")" 2>&1 | grep -v "^Warning\|TClass\|does not exist"
[ -s out.root ] && mv out.root "$7" && echo "Job completed successfully: $7"
