O="res=.8,nmax=60,amax=12,dlim=1."
python3 ad.py sol_T6c_010.npz sol_T6c_011.npz D6 "$O,nmax=36" > D6.log 2>&1
python3 ad.py sol_C102_005.npz sol_C102_006.npz D102 "$O,res=1.,nmax=20" > D102.log 2>&1
python3 run.py E8_110 8 1.10 "$O,dlim=.7,av=[5.5,6.,6.5,7.]" > E8_110.log 2>&1
python3 run.py E8_105 8 1.05 "$O,dlim=.7,av=[5.5,6.,6.5,7.]" > E8_105.log 2>&1
python3 ad.py sol_E8_101_010.npz sol_E8_101_011.npz D101 "$O,nmax=40" > D101.log 2>&1
