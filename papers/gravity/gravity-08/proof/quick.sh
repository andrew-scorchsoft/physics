#!/bin/bash
# Build all four programs and check the archived tiles and stellar bounds.
set -euo pipefail
cd "$(dirname "$0")"
F="-O3 -march=native -frounding-math -std=c++17"
PY=${PYTHON:-python3}
mkdir -p build
pids=()
for name in lemma central sharp2 sharp3; do
    extra=()
    if [[ $name == sharp* ]]; then extra=(-DDEG=3); fi
    g++ $F "${extra[@]}" "$name.cpp" -o "build/$name" &
    pids+=("$!")
done
for pid in "${pids[@]}"; do wait "$pid"; done
ln -sf build/central central
./build/lemma 3 .03 | tee build/lemma.log
grep -q ': VERIFIED$' build/lemma.log
./build/central W3 16
for u in .2640713057 .2640713058; do
    ./build/central star .333 "$u" "$u" 1e-10 .6 | tee "build/star-$u.log"
    grep -q '^ok 1 ' "build/star-$u.log"
done
"$PY" cover.py
"$PY" low.py > low_check.txt
test "$(grep -c ' STABLE$' low_check.txt)" -eq "$(awk 'NF {n++} END {print n-1}' ../table.csv)"
echo "All lower-bound stars stable"
