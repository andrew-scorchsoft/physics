python3 dt.py - q_QT8_1.0000.npz U100 "direc=-1,ds=.5,dlim=.8,nmax=22,K_max=2e6" > U100.log 2>&1
python3 th.py q_QT8_1.0000.npz S100 "dl=.4,dlmax=.9,lmin=1e-7" > S100.log 2>&1
