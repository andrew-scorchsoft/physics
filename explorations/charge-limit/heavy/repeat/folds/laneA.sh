O="res=.8,nmax=60,amax=12,dlim=.8"
python3 run.py E8_10025 8 1.0025 "$O,nmax=36,av=[6.,6.5,7.]" > E8_10025.log 2>&1
python3 run.py E7 7 1 "$O,av=[6.,6.5,7.]" > E7.log 2>&1
python3 run.py E10 10 1 "$O,nmax=36,av=[6.,6.5,7.]" > E10.log 2>&1
python3 run.py E2 2 1 "$O,av=[5.,6.,6.5]" > E2.log 2>&1
