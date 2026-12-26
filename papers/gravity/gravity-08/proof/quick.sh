#!/bin/bash
# Rebuild the programs and rerun everything except the tiles. About a minute on two cores. Needs g++ and Python with numpy and scipy.
set -e; cd "$(dirname "$0")"; F="-O3 -march=native -frounding-math -std=c++17"; PY=${PYTHON:-python3}; mkdir -p build
g++ $F lemma.cpp -o build/lemma & g++ $F central.cpp -o build/central & g++ $F -DDEG=3 sharp2.cpp -o build/sharp2 & g++ $F -DDEG=3 sharp3.cpp -o build/sharp3 & wait
ln -sf build/central central
( ./build/lemma 3 .03 | tail -1 ) & 
( ./build/central W .333 .0120 .0139 .262 .264 .329 .3465 .98 1.006 .6 .02246 .031 16 | tail -1 ) &
( for u in .2640713057 .2640713058; do ./build/central star .333 $u $u 1e-10 .6 | sed -n 2p; done ) &
wait; $PY cover.py; $PY low.py > low_check.txt; grep -c STABLE low_check.txt
