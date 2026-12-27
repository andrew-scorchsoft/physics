python3 dt.py ../w/sol_E6_$1.npz ../w/sol_E6_$2.npz H6 "nmax=9,amax=7.75,dlim=.8" > H6.log 2>&1
L=$(ls s_H6_0*.npz | tail -1)
python3 th.py $L S6 "dl=.3,dlmax=.8,lmin=1e-7" > S6.log 2>&1
