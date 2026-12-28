export OMP_NUM_THREADS=1
python3 small.py 16 2. "{}" s_R0.025_N16.pkl .023 .0205 .018 .016 .014 .012 .0105 .009 .0078 .0067 .0058 .005 .004 .003 > sm16.log 2>&1
python3 nohole.py 20 1.55 4 5.5 6.5 6.8 6.95 6.98 6.99 7.0 > nh20b.log 2>&1
