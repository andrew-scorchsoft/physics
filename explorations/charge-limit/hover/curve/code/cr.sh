export OMP_NUM_THREADS=1
python3 nohole.py 20 1.5 4 5 6 6.5 6.8 6.95 7.0 > nh20.log 2>&1
python3 nohole.py 24 1.55 4 5.5 6.5 6.95 7.0 > nh24.log 2>&1
python3 coldrun.py .663 20 -4,-6,-8 > cold1.log 2>&1
python3 coldrun.py .2 20 -8,-11,-14 > cold2.log 2>&1
python3 coldrun.py 1 20 -4,-5.5,-7 > cold3.log 2>&1
