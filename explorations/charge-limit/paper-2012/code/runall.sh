#!/bin/bash
export OMP_NUM_THREADS=1
cd "$(dirname "$0")"
for q in 0.59 0.60 0.62 0.65 0.68 0.70 0.71 0.72 0.75; do ./walk $q 0.1 1.0 1.3 1 450 0.1 1e-12 3e-9 > ../out/main_$q.txt; done
for q in 0.56 0.57 0.58 0.584; do ./walk $q 0.1 1.0 1.3 1 70 0.12 1e-12 1e-7 > ../out/green_$q.txt
read a b < <(./trans $q 1.7 1 3 40000 | awk '$1=="->0"{print $2*0.99999,$3*1.00001}'); echo $q $a $b
./walk $q 1.7 $a $b 1 160 0.06 1e-13 1e-8 > ../out/redup_$q.txt; ./walk $q 1.7 $a $b -1 160 0.06 1e-13 3e-9 > ../out/reddn_$q.txt; done
for q in 0.59 0.60; do read a b < <(./trans $q 3 1 30 20000 | awk '$1=="->0"{print $2*0.9999,$3*1.0001}');  ./walk $q 3 $a $b 1 40 0.12 1e-12 1e-7 > ../out/detup_$q.txt; ./walk $q 3 $a $b -1 90 0.1 1e-12 1e-8 > ../out/detdn_$q.txt; done
echo done
