export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P=python
pkill -STOP -f lancz.py
for c in "4000 0:6 .05 150" "8000 0:6 .025 150" "16000 0:6 .0125 170" "32000 0:6 .00625 200" "64000 0:4 .003125 250"; do set -- $c
 $P det.py 2 $3 $1 $2 16 $4 T 110 det.jsonl; done
for c in "30000 0:4" "100000 0:3" ; do set -- $c; $P det.py 4 0 $1 $2 6 120 T 14 det.jsonl; done
pkill -CONT -f lancz.py
