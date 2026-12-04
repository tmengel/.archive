#!/bin/bash

root -l -b -q "Fun4All_WaveformSim_wNoise.C(0)"
root -l -b -q "Fun4All_WaveformSim_wNoise.C(1)"
root -l -b -q "Fun4All_WaveformSim_wNoise.C(2)"
root -l -b -q "Fun4All_WaveformSim_wNoise.C(3)"
root -l -b -q quickplot.C

