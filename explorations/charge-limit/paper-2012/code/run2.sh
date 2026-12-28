#!/bin/bash
cd "$(dirname "$0")"
for q in 0.66 0.67; do ./walk $q 0.1 1.0 1.3 1 450 0.1 1e-12 3e-9 > ../out/main_$q.txt; done
for q in 0.559 0.56 0.565 0.57 0.575; do
read a b < <(./trans $q 1.7 1 3 100000 | awk '$1=="->0"{print $2*0.999995,$3*1.000005}'); echo $q $a $b
./walk $q 1.7 $a $b -1 500 0.03 1e-13 3e-9 > ../out/reddn_$q.txt; ./walk $q 1.7 $a $b 1 600 0.1 1e-12 3e-9 > ../out/redup_$q.txt;  done
echo done
