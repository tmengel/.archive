#!/bin/bash
# pinned to new.15 (2026-10-13): install/ is built against it; "new" moved to new.20
source /opt/sphenix/core/bin/sphenix_setup.sh -n new.15
export INSTALLDIR="/sphenix/user/tmengel/flowSub/install"
mkdir -p "$INSTALLDIR"
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR
