while kill -0 6708 2>/dev/null; do sleep 1; done
python3 rg.py q_N3_1.05.npz T3105 "sec=1,dl=.15,dlmax=.6,lmin=1e-9,hs=.06,nc=40,chm=.5,nmax=60,ximax=1e-2" > T3105.log 2>&1
