#!/bin/bash

TODATE="april30"

RUNS=(31)
PTJETS=(10 20 30)
CALOSCALING=(0)
FLOWFLAGS=(0 1 2)

DATBASE="/sphenix/tg/tg01/jets/tmengel/mdc2"
LISTDIR="$(pwd)"
mkdir -p "$LISTDIR"

OUTBASE="${DATBASE}/${TODATE}"

for RUN in "${RUNS[@]}"; do
    for PTJET in "${PTJETS[@]}"; do
        for SCALE_CALO in "${CALOSCALING[@]}"; do
            for FLOWFLAG in "${FLOWFLAGS[@]}"; do                
              samplename="run${RUN}_$( [ $PTJET -eq 0 ] && echo "mb" || echo "jet${PTJET}" )_$( [ $SCALE_CALO -eq 1 ] && echo "scaled_${TODATE}" || echo "${TODATE}" )_flow${FLOWFLAG}_matched_v2"
              datadir="${OUTBASE}/${samplename}"
              if [[ ! -d "$datadir" ]]; then
                echo "Warning: Directory $datadir does not exist. Skipping."
                continue
              fi
              listdir="${LISTDIR}/${samplename}"
              if [[ -d "$listdir" ]]; then
                rm -rf "$listdir"
              fi
              mkdir -p "$listdir"
              master="${listdir}/all.list"
              find "$datadir" -type f -name "*.root" | sort -u > "${master}"
              split -d -a 3 -l 1000 \
                --additional-suffix=".list" \
                "${master}" \
                "${listdir}/${samplename}-"
              rm -f "${master}"
              master="${LISTDIR}/${samplename}_args.list"
              if [[ -f "$master" ]]; then
                rm -f "$master"
              fi
              touch "$master"
              find "$listdir" -type f -name "*.list" | sort -u > "$master"
              echo "Argument list for $samplename written to $master"

            done
        done
    done
done
