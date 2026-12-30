#!/bin/sh
# about 5 minutes on 4 cores
cd "$(dirname "$0")"; mkdir -p output; export OMP_NUM_THREADS=1
( echo "step1.py"; echo "rho_test.py signs"; for u in 9 11 13.5 60 85 200 4000; do echo "rho_test.py rho $u"; done
  for p in p1 worst; do echo "kinetic.py $p"; echo "rho_test.py unfixed $p"; done
  for p in KE 44 p1 p2 worst; do echo "flag_spec.py $p"; done; echo "flag_spec.py p1 0"; echo "flag_spec.py p1 5"; echo "flag_spec.py worst 1 1.1/144"
  echo "cp2t2.py"; echo "cp2t2.py 1 2.7" ) | xargs -P4 -I{} sh -c 'o=$(echo "{}" | tr " /" "_-"); python3 -B {} > "output/$o.txt" 2>&1'
