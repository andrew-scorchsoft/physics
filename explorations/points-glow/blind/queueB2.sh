export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P=python
$P lancz.py 4 0 200000 0:2 6 160 lan.jsonl
$P lancz.py 4 1 100000 0:2 5 200 lan.jsonl
$P lancz.py 4 0 400000 0:1 6 170 lan.jsonl
