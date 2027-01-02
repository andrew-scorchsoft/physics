#!/bin/sh
set -e
cd "$(dirname "$0")"
for f in check_flux_class check_chain check_reps check_integrals check_L0zero; do python3 -B $f.py > $f.log; echo "$f PASS"; done
