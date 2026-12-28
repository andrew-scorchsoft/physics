export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P=python
for d in 4 2; do for c in "250 0:40" "500 0:40" "1000 0:30" "2000 0:16" "4000 0:10"; do set -- $c
 for m in 0 0.04 0.25 1; do [ $d = 4 -a $m = 0.04 ] && continue; $P dense.py $d $m $1 $2 dense.jsonl; done; done; done
for m in 0 1; do $P dense.py 4 $m 8000 0:3 dense.jsonl; done
for m in 0 0.04 0.25; do $P dense.py 2 $m 8000 0:3 dense.jsonl; done
