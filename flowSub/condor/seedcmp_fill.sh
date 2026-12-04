#!/bin/bash
# seedcmp_fill.C for one block: $1 sample  $2 first DST index  $3 n DSTs  $4 weight  $5 lead lo  $6 lead hi  $7 output
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
W=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}; cd "$W" || exit 1
cp $D/macros/seedcmp_fill.C .
root -l -b -q "seedcmp_fill.C+(\"$1\", $2, $3, \"$W/out.root\", $4, $5, $6)" 2>&1 | grep -v "^Warning\|TClass\|does not exist"
[ -s out.root ] && mv out.root "$7" && echo "Job completed successfully: $7"
