#!/bin/sh
# full rerun, about 2 minutes, one process at a time
set -e; cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1
for s in part1 exact gram trial_cert charpoly sturm singlet extras even; do echo "=== $s"; python3 $s.py; done
echo "=== sharp"; python3 sharp.py verify
