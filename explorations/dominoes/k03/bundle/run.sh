#!/bin/bash
# One core, about two hours. Usage: run.sh <folder with bundle1..3> <output folder>. Seeds are 1e6*T + k so that no two sizes share points.
B=$1; O=$2; mkdir -p $O
go(){ # dim T seeds blocks
 cut=$(python3 -c "print(round({1:5*$2**(1/3),2:3.9*$2**.24,3:3.7*$2**.185}[$1],1))")
 nice $B/bundle$1 run $2 $cut $(( $2*1000000 )) $3 $4 $O/d$1-T$2 2>> $O/log.txt; }
for a in "1 16 20000" "1 32 20000" "1 64 20000" "1 128 20000" "1 256 16000" "2 16 20000" "2 32 20000" "2 64 10000" "3 8 20000" "3 16 10000" \
 "1 512 8000" "2 128 4000" "3 32 4000" "1 1024 3000" "2 256 1000" "3 64 700" "1 2048 1500" "3 128 150" "2 512 220" "1 4096 500" "1 8192 160" "2 1024 40"; do   # the 150 seeds of 3+1 T=128 were followed by 80 more, 128000150 onwards; T=256 was dropped
 set -- $a; go $1 $2 $3 $(( $3<40 ? $3 : 40 )); done
echo finished >> $O/log.txt
