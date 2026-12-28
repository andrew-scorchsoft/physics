export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P=python
while pgrep -f queueC.sh >/dev/null; do sleep 5; done
for m in 0.04 0.25; do $P lancz.py 2 $m 64000 0:2 5 700 lan.jsonl; done
