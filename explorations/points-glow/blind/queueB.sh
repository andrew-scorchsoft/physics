export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P=python
$P lancz.py 4 0 4000 0:3 24 150 lan.jsonl
$P lancz.py 4 0 16000 0:4 12 150 lan.jsonl
$P lancz.py 4 0 50000 0:3 10 150 lan.jsonl
$P lancz.py 4 1 16000 0:4 12 150 lan.jsonl
$P lancz.py 4 0 100000 0:3 8 150 lan.jsonl
$P lancz.py 4 1 50000 0:3 8 150 lan.jsonl
$P lancz.py 4 0 200000 0:3 6 160 lan.jsonl
$P lancz.py 4 1 100000 0:2 6 160 lan.jsonl
$P lancz.py 4 0 400000 0:2 5 170 lan.jsonl
