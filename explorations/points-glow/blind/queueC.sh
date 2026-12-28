export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P=python
while pgrep -f queueA.sh >/dev/null; do sleep 10; done
for c in "500 0:16" "1000 0:12" "2000 0:8" "4000 0:4"; do set -- $c
 for a in "4 0" "4 1" "2 0" "2 0.04"; do $P states.py $a $1 $2 states.jsonl; done
 $P dense.py 5 0 $1 $2 box1.jsonl 1; $P dense.py 5 0 $1 $2 box2.jsonl 2; done
