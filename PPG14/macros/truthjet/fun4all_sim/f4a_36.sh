#!/bin/bash

source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export INSTALLDIR="/sphenix/user/tmengel/PPG14/install"
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

cd "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim"

PROC="${1}"


# PTJET="${2}"
PTJETS=(10 20 30)
scaled=(0 1)
for PTJET in "${PTJETS[@]}"; do
    for SCALE_CALO in "${scaled[@]}"; do
        cd "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/" || exit 1
        echo "Running with PTJET = $PTJET and SCALE_CALO = $SCALE_CALO"
        OUTDIR="/sphenix/tg/tg01/jets/tmengel/mdc2/run36/jet${PTJET}_$( [ $SCALE_CALO -eq 1 ] && echo "scaled_march6" || echo "march6" )"
        mkdir -p "$OUTDIR"
        OUTFILE="${OUTDIR}/jet${PTJET}-$(printf "%05d" $PROC).root"
        root -l -b -q "Fun4All_Sim.C(-1, 36, $PROC, \"$OUTFILE\", \"MDC2\", $PTJET, $SCALE_CALO)"
        EXITCODE=$?
        if [ $EXITCODE -ne 0 ]; then
            echo "Error: Fun4All_Run2AuAu.C failed with exit code $EXITCODE"
            exit $EXITCODE
        fi
        
        OUTDIR_MATCHED="/sphenix/tg/tg01/jets/tmengel/mdc2/run36/jet${PTJET}_$( [ $SCALE_CALO -eq 1 ] && echo "scaled_march6" || echo "march6" )_matched"
        mkdir -p "$OUTDIR_MATCHED"
        MATCHED_FILE="${OUTDIR_MATCHED}/jet${PTJET}-$(printf "%05d" $PROC).root"
        cd "/sphenix/user/tmengel/PPG14/macros/truthjet/" || exit 1
        root -l -b -q "match.C(\"$OUTFILE\", \"$MATCHED_FILE\")"
        EXITCODE=$?
        if [ $EXITCODE -ne 0 ]; then
            echo "Error: match.C failed with exit code $EXITCODE"
            exit $EXITCODE
        fi
        echo "Execution completed successfully for PTJET = $PTJET and SCALE_CALO = $SCALE_CALO"
    done
done
echo "All executions completed successfully"



# OUTDIR="/sphenix/tg/tg01/jets/tmengel/mdc2/run31/jet${PTJET}_scaled_march6"
# mkdir -p "$OUTDIR"
# OUTFILE="${OUTDIR}/jet${PTJET}-$(printf "%05d" $PROC).root"
# root -l -b -q "Fun4All_Sim.C(-1, 31, $PROC, \"$OUTFILE\", \"MDC2\", $PTJET)"
# EXITCODE=$?
# if [ $EXITCODE -ne 0 ]; then
#     echo "Error: Fun4All_Run2AuAu.C failed with exit code $EXITCODE"
#     exit $EXITCODE
# fi
# # MATCHED_FILE="/sphenix/tg/tg01/jets/tmengel/mdc2/run31/jet10_scaled_march6_matched/jet10-$(printf "%05d" $PROC).root"
# OUTDIR_MATCHED="/sphenix/tg/tg01/jets/tmengel/mdc2/run31/jet${PTJET}_scaled_march6_matched"
# mkdir -p "$OUTDIR_MATCHED"
# MATCHED_FILE="${OUTDIR_MATCHED}/jet${PTJET}-$(printf "%05d" $PROC).root"

# cd "/sphenix/user/tmengel/PPG14/macros/truthjet/"
# root -l -b -q "match.C(\"$OUTFILE\", \"$MATCHED_FILE\")"
# EXITCODE=$?
# if [ $EXITCODE -ne 0 ]; then
#     echo "Error: match.C failed with exit code $EXITCODE"
#     exit $EXITCODE
# fi

# echo "Execution completed successfully"