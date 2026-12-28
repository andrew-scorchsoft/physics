cd .
python3 code/paper.py 44 80 0.001 8.5,9,9.4 420
python3 code/paper.py 44 100 0.001 8.5,9,9.5 600
bash code/batch3.sh > state/batch3.out 2>&1
python3 code/paper.py 44 140 0.001 8.5,9,9.5,10 1000
echo ALLDONE
