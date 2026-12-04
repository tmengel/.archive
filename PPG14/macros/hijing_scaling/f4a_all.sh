#!/bin/bash

source /opt/sphenix/core/bin/sphenix_setup.sh -n new
export INSTALLDIR="/sphenix/user/tmengel/PPG14/macros/hijing_scaling/install"
source $OPT_SPHENIX/bin/setup_local.sh $INSTALLDIR

MACRODIR="/sphenix/user/tmengel/PPG14/macros/hijing_scaling/"

TODATE="june20"
OUTBASE="/sphenix/tg/tg01/jets/tmengel/mdc2/${TODATE}"
mkdir -p "$OUTBASE"

PROC="${1}"

NEVENTS=-1
RUN=31

PTJETS=(10 20 30)
CALOSCALING=(0 1 2)

for PTJET in "${PTJETS[@]}"; do
    for SCALE_CALO in "${CALOSCALING[@]}"; do

        cd "$MACRODIR" || exit 1

        if [ "$PTJET" -eq 0 ]; then
            sample_tag="mb"
        else
            sample_tag="jet${PTJET}"
        fi

        case "$SCALE_CALO" in
            1) scale_tag="scaled_${TODATE}" ;;
            2) scale_tag="scaled2_${TODATE}" ;;
            *) scale_tag="unscaled_${TODATE}" ;;
        esac

        OUTDIR="${OUTBASE}/run${RUN}_${sample_tag}_${scale_tag}"
        mkdir -p "$OUTDIR"

        OUTFILE="${OUTDIR}/$( [ $PTJET -eq 0 ] && echo "mb" || echo "jet${PTJET}" )-$(printf "%05d" $PROC).root"

        root -l -b -q "Fun4All_Scaling.C(${NEVENTS}, ${RUN}, $PROC, $PTJET, $SCALE_CALO, \"$OUTFILE\")"
        EXITCODE=$?
        if [ $EXITCODE -ne 0 ]; then
            echo "Error: Fun4All_Scaling.C failed with exit code $EXITCODE"
            continue
        fi
    
        echo "Execution completed successfully for RUN = $RUN, PTJET = $PTJET and SCALE_CALO = $SCALE_CALO"
    
    done
done

echo "All executions completed successfully"
