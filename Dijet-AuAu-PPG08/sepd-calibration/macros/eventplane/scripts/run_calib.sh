#!/bin/bash

basedir="/sphenix/user/tmengel/Dijet-AuAu-PPG08/sepd-calibration"
#runlist="${basedir}/run2auau_ana509_2024p022_v001_dst_calofitting_grl.list"
runlist="/sphenix/user/tmengel/Dijet-AuAu-PPG08/sepd-calibration/macros/eventplane/scripts/testlist.list"
script="${basedir}/macros/eventplane/scripts/runProd.py"
outputdir="${basedir}/calibrations"
outputdir="/sphenix/user/tmengel/Dijet-AuAu-PPG08/sepd-calibration/macros/eventplane/scripts/out"
prodtag="ana509_2024p022_v001"
cdbtag="ProdA_2024"
f4a="${basedir}/macros/eventplane/macros/Fun4All_sEPD.C"
qveccalib="${basedir}/macros/eventplane/script/genQVecCalib.sh"


python3 ${script} -i ${runlist} -v



#python3 ${script} -i ${runlist} -o ${outputdir} -t1 ${prodtag} -t2 ${cdbtag} -i2 ${f4a} –e2 ${qveccalib}



