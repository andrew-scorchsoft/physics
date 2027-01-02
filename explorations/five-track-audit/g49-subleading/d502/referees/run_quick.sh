#!/bin/bash
# The referees' scripts that finish in about a minute each. Slower ones are listed in superspace/REPORT.md.
set -e
cd "$(dirname "$0")"
run(){ (cd "$1"; shift; python3 -B "$@" > /dev/null); echo "PASS $*"; }
for f in check_flux_class check_chain check_reps check_integrals check_L0zero; do run infrared $f.py; done
for f in toy_vortex strict_scan spectator_coh cone kinematics; do run gauge-volume $f.py; done
for f in check_regions check_annulus; do run regions $f.py; done
run superspace find_points.py; run superspace check_algebra.py; run superspace onshell_only.py; run superspace check_gauss.py
run superspace test_ideal.py 1 1 400 99999; run superspace test_ideal.py 2 1 1000 8000
rm -f superspace/pts_k2.pkl superspace/jm.pkl
