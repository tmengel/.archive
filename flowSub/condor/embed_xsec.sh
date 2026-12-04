#!/bin/bash
# runs crosschecks/uecomp/macros/embed_xsec.C -> crosschecks/uecomp/output/xsec_embed.txt
source /sphenix/user/tmengel/flowSub/setup.sh > /dev/null 2>&1
D=/sphenix/user/tmengel/flowSub/crosschecks/uecomp
W=$(mktemp -d); cp $D/macros/embed_xsec.C $W/; cd $W || exit 1
root -l -b -q "embed_xsec.C+(\"$D/output/xsec_embed.txt\", 300)" 2>&1 | grep -v "^Warning\|TClass"
