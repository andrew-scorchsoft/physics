python3 th.py q_QD10_10.00.npz S10a "dl=.4,dlmax=.9,lmin=1e-8,hs=.07,nc=36,rlag=1." > S10a.log 2>&1
python3 th.py s_D6L_010.npz D6m "dl=.5,lmin=1e-30,hs=.055,nc=44,nmax=2,rlag=1.5" > D6m.log 2>&1
python3 th.py s_D110L_008.npz D110m "dl=.5,lmin=1e-30,hs=.055,nc=44,nmax=2,rlag=1.5" > D110m.log 2>&1
