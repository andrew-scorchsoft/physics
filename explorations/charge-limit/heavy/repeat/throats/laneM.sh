while kill -0 8407 2>/dev/null; do sleep 1; done
python3 dt.py ../v/sol_T6c_004.npz ../v/sol_T6c_005.npz H6 "nmax=5,amax=9.,dlim=.8" > H6.log 2>&1
python3 th.py s_H6_003.npz S6 "dl=.3,dlmax=.8,lmin=1e-7" > S6.log 2>&1
