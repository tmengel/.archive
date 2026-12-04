#!/bin/bash
base=/sphenix/user/tmengel/AuAu-Dijets/skimmer
build=ana.502

installdir=$base/install
mkdir -p $installdir

srcLocal $installdir $build
srcLocal
srcdir=$base/src
subs=(underlyingevent eventselector)
for sub in "${subs[@]}"; do
    buildModule $srcdir/$sub/ 
    srcLocal
done
srcLocal