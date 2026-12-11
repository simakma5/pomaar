#!/usr/bin/env bash
# Trust checks of the ULA comparison (nominal solves, 3 m on boresight, inline layout: the
# largest Tx-Rx baselines). T4: ray density 8 against 4 per wavelength; the second solve of each
# pair puts the setup back to 4. Run from the repository root; exports t_*.npz.
set -euo pipefail
cd "$(dirname "$0")/../../../../.."
run() { ansys-vnc exec python src/pomaar/simulator/investigations/ula_comparison/export.py "$@"; }
INLINE="layoutStacked=0 gapTxRxElevation=63.786mm targetRange=3meter targetAzimuth=0deg targetRoll=0deg"

for design in ULATrihedral ULADihedral ULASphere; do
    run "$design" --name "t_${design#ULA}_inline_3m_r8" --nominal-solve --sweep-variable none \
        --ray-density 8 --set $INLINE
    run "$design" --name "t_${design#ULA}_inline_3m_r4" --nominal-solve --sweep-variable none \
        --ray-density 4 --set $INLINE
done
echo "Trust checks finished."
