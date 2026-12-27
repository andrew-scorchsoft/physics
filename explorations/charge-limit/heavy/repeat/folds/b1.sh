while kill -0 26629 2>/dev/null; do sleep 1; done
python3 ad.py ../w/sol_E8_010.npz ../w/sol_E8_011.npz G8 "nmax=60,dlim=.5,amax=10.5" > G8.log 2>&1
python3 ad.py ../w/sol_E10_010.npz ../w/sol_E10_011.npz G10 "nmax=60,dlim=.5,amax=10.5" > G10.log 2>&1
