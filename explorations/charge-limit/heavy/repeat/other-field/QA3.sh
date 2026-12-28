while kill -0 7281 2>/dev/null; do sleep 1; done
python3 rg.py q_N3_1.20.npz T3120 "sec=1,dl=.15,dlmax=.5,lmin=1e-14,amax=20.,hs=.06,nc=40,chm=.5,nmax=60,ximax=1e-2" > T3120.log 2>&1
