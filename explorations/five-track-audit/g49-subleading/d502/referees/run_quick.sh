#!/bin/bash
# The referees' scripts, run side by side. Slower ones are listed in superspace/REPORT.md.
cd "$(dirname "$0")"
run(){ if (cd "$1"; shift; python3 -B "$@" > /dev/null 2>&1); then echo "PASS $*"; else echo "FAIL $*"; return 1; fi; }
infra(){ for f in check_flux_class check_chain check_reps check_integrals check_L0zero; do run infrared $f.py || return 1; done; }
gauge(){ for f in toy_vortex strict_scan spectator_coh cone kinematics; do run gauge-volume $f.py || return 1; done; }
regio(){ for f in check_regions check_annulus; do run regions $f.py || return 1; done; }
super(){ run superspace find_points.py && run superspace check_algebra.py && run superspace onshell_only.py && run superspace check_gauss.py || return 1
  run superspace test_ideal.py 1 1 400 99999 & a=$!; run superspace test_ideal.py 2 1 1000 8000; r=$?; wait $a || r=1; rm -f superspace/pts_k2.pkl superspace/jm.pkl; return $r; }
loop(){ if sh loophole/run_all.sh > /dev/null 2>&1; then echo "PASS loophole"; else echo "FAIL loophole"; return 1; fi; rm -f loophole/A.pkl loophole/ker.pkl loophole/newcls.pkl; }
period(){ for f in toy_bv slices orbits real_uniqueness; do run period $f.py || return 1; done; }
pids=(); for j in infra gauge regio super loop period; do $j & pids+=($!); done
bad=0; for p in "${pids[@]}"; do wait $p || bad=1; done
[ $bad = 0 ] && echo ALL PASS; exit $bad
