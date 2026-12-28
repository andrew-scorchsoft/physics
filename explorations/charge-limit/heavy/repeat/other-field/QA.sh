while kill -0 6285 2>/dev/null; do sleep 1; done
python3 rg.py q_N3_1.02.npz T3102 "sec=1,dl=.2,dlmax=.6,lmin=1e-9,hs=.06,nc=40,chm=.5,nmax=60,ximax=1e-2" > T3102.log 2>&1
