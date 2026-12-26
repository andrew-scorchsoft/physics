#!/bin/bash
# Certify one cap: run_cap.sh 0.6 . Needs prove6 built against CAPD (see README.md) and python3 with numpy and scipy. Takes one core for up to an hour.
cd "$(dirname "$0")"; s=$1; mkdir -p G; rm -f G/${s}_* G/$s.log; [ -f par/s$s.strip ] || python3 strip.py $s
export AS=1 STRIP=par/s$s.strip
for c in I A B0 B1 S N; do n=16; o=6; case $c in I|B0) o=8;; A) o=8; n=1;; esac
 for ((i=0;i<n;i++)); do ./prove6 par/g$s.par $c 40 $o 0.0625 $i $n G/${s}_${c}_$i 2>/dev/null | tail -1 >> G/$s.log; done; done
python3 cover5.py $s
