#!/bin/bash

mod=$1
cd /sphenix/user/tmengel/AuAu-Dijets/src/${1}/build || exit 1
make -j 4
make install
cd /sphenix/user/tmengel/AuAu-Dijets/macros
