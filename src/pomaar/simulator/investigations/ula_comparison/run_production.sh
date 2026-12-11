#!/usr/bin/env bash
# Production run of the ULA comparison: per target design two parametric setups, InlineSweep
# (layoutStacked 0) and StackedSweep (layoutStacked 1, gapTxRxElevation 2 and 6 lambda), each
# over targetRange 3, 5, 7 m and targetAzimuth 0, 20 deg (the dihedral also over targetRoll 0,
# 90 deg); then one export per layout, azimuth and roll over targetRange. Run from the
# repository root. gapTxRxElevation is given as the exact numbers 2 and 6 x 31.893 mm, so that
# the solved variations and the exports' nominal values match.
set -euo pipefail
cd "$(dirname "$0")/../../../../.."
PROJECT=~/Projects/AEDT/ula_comparison/ula_comparison.aedt
sweep() { ansys-vnc exec python src/pomaar/simulator/tools/sweep.py "$@" --project "$PROJECT"; }
export_() { ansys-vnc exec python src/pomaar/simulator/investigations/ula_comparison/export.py "$@"; }
RANGES="LIN 3meter 7meter 2meter"
AZIMUTHS="LIN 0deg 20deg 20deg"
H2=63.786mm
H6=191.358mm
STEP=127.572mm  # H6 - H2: StackedSweep solves H2 and H6

for design in ULASphere ULATrihedral ULADihedral; do
    if [ "$design" = ULADihedral ]; then ROLLS=(0 90); ROLL="LIN 0deg 90deg 90deg"; else ROLLS=(0); ROLL="0deg"; fi
    common=(--sweep targetRange "$RANGES" --sweep targetAzimuth "$AZIMUTHS" --sweep targetRoll "$ROLL")
    sweep "$design" --name InlineSweep --sweep layoutStacked 0 --sweep gapTxRxElevation "$H2" \
        "${common[@]}" --solve
    sweep "$design" --name StackedSweep --sweep layoutStacked 1 \
        --sweep gapTxRxElevation "LIN $H2 $H6 $STEP" "${common[@]}" --solve
    for az in 0 20; do
        for roll in "${ROLLS[@]}"; do
            suffix=""; [ "$design" = ULADihedral ] && suffix="_roll$roll"
            fixed="targetAzimuth=${az}deg targetRoll=${roll}deg"
            export_ "$design" --name "${design}_inline_az${az}${suffix}" \
                --set layoutStacked=0 gapTxRxElevation=$H2 $fixed
            export_ "$design" --name "${design}_stacked2_az${az}${suffix}" \
                --set layoutStacked=1 gapTxRxElevation=$H2 $fixed
            export_ "$design" --name "${design}_stacked6_az${az}${suffix}" \
                --set layoutStacked=1 gapTxRxElevation=$H6 $fixed
        done
    done
done
echo "Production run finished."
