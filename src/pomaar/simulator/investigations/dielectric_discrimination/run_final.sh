#!/usr/bin/env bash
# The cheap runs that close the investigation (each at about PEC cost, no ray splitting):
# lossy poles as one-sided half-space coatings (no internal echo, which their loss removes
# anyway), and the pole-ground dihedral on a ground sheet (PEC, or an asphalt half-space
# coating as in the Ansys road example). One process at a time: never attach a second PyAEDT
# client while one of these runs. Run from the repository root on the host.
set -uo pipefail
dir=src/pomaar/simulator/investigations/dielectric_discrimination
logs=data/interim/dielectric_discrimination/logs
mkdir -p "$logs"
run() { ansys-vnc exec python "$@" 2>&1 | grep -v "PyAEDT INFO"; }
build_solve() {  # design, build arguments...
    local name=$1; shift
    echo "=== $(date +%H:%M) $name"
    run "$dir/build_scene.py" "$@" --design "$name" --overwrite | tee -a "$logs/build.log"
    run "$dir/solve.py" "$name" | tee -a "$logs/solve.log"
}
ground=(--ground-height 500mm --ground-model sheet)

build_solve DD_WoodGreenCoat wood_green --coating
echo "=== $(date +%H:%M) DD_PecGroundAsphalt"
run "$dir/solve.py" DD_PecGroundAsphalt | tee -a "$logs/solve.log"
build_solve DD_PecGroundPec pec "${ground[@]}" --ground pec
build_solve DD_WoodGreenCoatGroundAsphalt wood_green --coating "${ground[@]}" --ground asphalt
build_solve DD_WoodDryCoat wood_dry --coating
build_solve DD_ConcreteCoat concrete --coating
echo "=== $(date +%H:%M) done"
