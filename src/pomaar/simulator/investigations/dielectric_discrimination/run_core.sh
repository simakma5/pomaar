#!/usr/bin/env bash
# Core runs, in order of information value (a solve takes ~5-10 min): each case is built
# (vertical cylinder at 3 m, height 5 m, monostatic dual-pol), solved and exported before the
# next. Radius 300 mm designs are DD_<Case>, radius 100 mm ones DD_<Case>R100, the cylinder on
# an asphalt ground slab DD_<Case>Ground.
# Run from the repository root on the host; every step runs in the ansys-vnc container.
set -uo pipefail
dir=src/pomaar/simulator/investigations/dielectric_discrimination
logs=data/interim/dielectric_discrimination/logs
mkdir -p "$logs"
run() { ansys-vnc exec python "$@" 2>&1 | grep -v "PyAEDT INFO"; }
design() { python3 -c "import sys; print('DD_' + ''.join(p.capitalize() for p in sys.argv[1].split('_')))" "$1"; }

case_run() {  # case radius-suffix radius
    local name
    name="$(design "$1")$2"
    echo "=== $(date +%H:%M) $name"
    run "$dir/build_scene.py" "$1" --radius "$3" --design "$name" | tee -a "$logs/build.log"
    run "$dir/solve.py" "$name" | tee -a "$logs/solve.log"
}

ground_run() {  # case: cylinder (radius 300 mm) on an asphalt slab 0.5 m below the radar
    local name
    name="$(design "$1")Ground"
    echo "=== $(date +%H:%M) $name"
    run "$dir/build_scene.py" "$1" --ground-height 500mm --ground asphalt --design "$name" \
        | tee -a "$logs/build.log"
    run "$dir/solve.py" "$name" | tee -a "$logs/solve.log"
}

case_run polyethylene "" 300mm
case_run pec R100 100mm
case_run polyethylene R100 100mm
case_run plastic R100 100mm
ground_run pec
ground_run wood_green
case_run wood_green "" 300mm
case_run plastic "" 300mm
case_run wood_green R100 100mm
case_run concrete "" 300mm
case_run wood_dry "" 300mm
echo "=== $(date +%H:%M) done"
