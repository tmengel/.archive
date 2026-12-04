#!/bin/bash

source /opt/sphenix/core/bin/sphenix_setup.sh -n new
cd "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles"


hadd -k -f "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v3.root" $(cat /sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr04_old.list)
