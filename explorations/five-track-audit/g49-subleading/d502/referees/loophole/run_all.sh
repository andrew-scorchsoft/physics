#!/bin/sh
# A.py writes the cache that the class scripts read, so it goes first. The rest is independent.
cd "$(dirname "$0")"
run(){ for f in "$@"; do python -B $f.py > $f.out 2>&1 && echo "PASS $f" && rm -f $f.out || { echo "FAIL $f, see $f.out"; return 1; }; done; }
run A || exit 1
run C rate & p1=$!; run cone triv & p2=$!; run ext & p3=$!; run cls cls2 cls3 spec & p4=$!
bad=0; for p in $p1 $p2 $p3 $p4; do wait $p || bad=1; done
rm -f A.pkl ker.pkl newcls.pkl
[ $bad = 0 ] && echo ALL PASS; exit $bad
