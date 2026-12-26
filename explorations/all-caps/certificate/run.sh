#!/bin/bash
# Rebuild and rerun everything. About 2 minutes on 2 cores (not counting sym*.py). Needs g++ (x86-64), python3 with numpy, scipy, sympy; clang++ optional.
cd "$(dirname "$0")"; mkdir -p run
g++ -O3 -march=native -frounding-math -std=c++17 prove.cpp -o prove 2>/dev/null || exit 1
r(){ b=$1;t=$2;L=$3;md=$4;shift 4; rm -f run/$t?.txt; for i in 0 1; do ./$b $L $i 2 $md run/$t$i.txt "$@" & done; wait; tail -qn1 run/$t?.txt; python3 cover.py run/$t?.txt; }
echo "== main proof";                                              r prove main 3 24
echo "== stronger: T >= 0.30 (b+n^2)(1+K^2) where P>=0";          r prove ct30_ 3 26 0 0.30
if which clang++ >/dev/null; then echo "== second compiler, other degrees and grid"; clang++ -O2 -march=native -frounding-math -ffp-model=strict -std=c++17 -DDEGP=4 -DDEGC=5 prove.cpp -o prove_clang 2>/dev/null && r prove_clang clang 4 24; fi
echo "== must fail: T >= 0.33 (...) (true minimum about 0.32)";   r prove neg33_ 3 16 0 0.33
echo "== must fail: forcing of eta lowered by 8";                 r prove neg8_ 3 10 2
echo "== must fail: forcing of eta positive pointwise";           r prove negp_ 3 9 3
echo "== double precision against enclosures"; python3 test.py 1 run/main0.txt run/main1.txt 2>/dev/null
echo "== independent definitions"; python3 fd.py 2>/dev/null; python3 hstar.py 2>/dev/null
[ "$1" = sym ] && { python3 sym.py; python3 sym16.py; }
exit 0
